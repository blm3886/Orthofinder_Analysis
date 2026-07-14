#!/usr/bin/env python3
"""Embed a SHARD of proteome FASTAs with ESM3 or ESMC — one .npz per proteome.

Loads the model ONCE and streams many proteomes (unlike the per-proteome scripts
that reload each time). Sharding lets several copies run in parallel on one GPU:
worker i of N handles every proteome where (index %% N == i).

Resumable: a proteome whose output .npz already exists is skipped.

ESM3 and ESMC share the same SDK path (encode -> logits(return_embeddings=True)),
so one worker handles both; only the load line differs. Both force bf16 on GPU.

Example (called by run_embeddings.sh):
    python embed_worker.py --model esm3 --fasta-dir <dir> --out-dir <dir> --shard 0 --nshards 2
"""
from __future__ import annotations

import argparse
import logging
import time
from pathlib import Path
from typing import Iterator

import numpy as np
import torch

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")

# generator: yields one (protein_id, sequence) tuple per protein in the FASTA
def iter_fasta(path: Path) -> Iterator[tuple[str, str]]:
    name, chunks = None, []
    with path.open() as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)

# remove invalid amino acids from teh input string
def clean_sequence(seq: str, max_len: int) -> str:
    seq = seq.upper().rstrip("*.")
    seq = "".join(aa if aa in VALID_AA else "X" for aa in seq)
    if max_len and len(seq) > max_len:
        seq = seq[:max_len]
    return seq


def load_model(model_name: str):
    """Return (model, ESMProtein, LogitsConfig, struct_vocabs). Both lines force bf16.
    struct_vocabs is set ONLY for esm3 (SASA + SS8 tracks); None for ESMC (sequence-only)."""
    from esm.sdk.api import ESMProtein, LogitsConfig
    struct_vocabs = None
    if model_name == "esm3":
        from esm.models.esm3 import ESM3
        # load model → GPU → eval mode
        #The loader — reads the esm3-sm-open-v1 weights from disk, builds the ESM3 architecture
        # to CUDA : Moves the model to the GPU — copies the weights from CPU RAM into GPU VRAM
        # Puts the model in evaluation (inference) mode — turns off training-only behaviors
        model = ESM3.from_pretrained("esm3-sm-open-v1").to("cuda").eval()
        # tokenizer vocabs so the per-residue argmax indices we store are decodable later
        from esm.tokenization import get_esm3_model_tokenizers
        from esm.utils.constants.models import ESM3_OPEN_SMALL
        tk = get_esm3_model_tokenizers(ESM3_OPEN_SMALL)
        struct_vocabs = {"sasa": list(tk.sasa.vocab), "ss8": list(tk.secondary_structure.vocab)}
    elif model_name in ("esmc_300m", "esmc_600m"):
        from esm.models.esmc import ESMC
        model = ESMC.from_pretrained(model_name).to("cuda").eval()
    else:
        raise ValueError(f"unknown --model {model_name}")
    return model, ESMProtein, LogitsConfig, struct_vocabs


def embed_proteome(model, ESMProtein, LogitsConfig, fasta: Path, out: Path,
                   max_len: int, log, log_every: int, struct_vocabs=None) -> int:
    capture = struct_vocabs is not None          # esm3 -> also grab per-residue SASA + SS8 (same forward pass)
    ids: list[str] = []
    embs: list[np.ndarray] = []
    ss8: list[np.ndarray] = []                   # per-protein per-residue SS8 token index (esm3 only)
    sasa: list[np.ndarray] = []                  # per-protein per-residue SASA bin index (esm3 only)
    t0 = time.perf_counter()
    with torch.no_grad():
        for i, (name, raw) in enumerate(iter_fasta(fasta)):
            seq = clean_sequence(raw, max_len)
            if not seq:
                continue
            protein = ESMProtein(sequence=seq)
            enc = model.encode(protein)
            # one forward pass; ask for SASA + secondary_structure too when esm3 (cheap — same trunk)
            cfg = (LogitsConfig(sequence=True, return_embeddings=True,
                                sasa=True, secondary_structure=True)
                   if capture else LogitsConfig(sequence=True, return_embeddings=True))
            o = model.logits(enc, cfg)
            embs.append(o.embeddings[0, 1:-1, :].mean(dim=0).float().cpu().numpy())
            if capture:                          # argmax over the track vocab -> one index per residue (drop BOS/EOS)
                ss8.append(o.logits.secondary_structure[0, 1:-1, :].argmax(-1).to("cpu").numpy().astype("int16"))
                sasa.append(o.logits.sasa[0, 1:-1, :].argmax(-1).to("cpu").numpy().astype("int16"))
            ids.append(name)
            if log_every and len(ids) % log_every == 0:
                rate = len(ids) / (time.perf_counter() - t0)
                log.info("  [%s] %d proteins | %.1f prot/s", fasta.stem, len(ids), rate)
    dim = embs[0].shape[0] if embs else 0
    arr = np.vstack(embs) if embs else np.empty((0, dim), dtype=np.float32)
    payload = dict(ids=np.array(ids), embeddings=arr.astype(np.float32))
    if capture:                                  # ragged per-residue arrays + the vocabs to decode them
        payload["ss8_idx"] = np.array(ss8, dtype=object)
        payload["sasa_idx"] = np.array(sasa, dtype=object)
        payload["ss8_vocab"] = np.array(struct_vocabs["ss8"])
        payload["sasa_vocab"] = np.array(struct_vocabs["sasa"])
    tmp = out.with_suffix(".npz.tmp")            # write-then-rename so partial files are never seen as done
    with open(tmp, "wb") as fh:                  # pass a file handle so np.savez_compressed writes exactly here
        np.savez_compressed(fh, **payload)
    tmp.rename(out)
    return len(ids)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", required=True, choices=["esm3", "esmc_300m", "esmc_600m"])
    ap.add_argument("--fasta-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--nshards", type=int, default=1)
    ap.add_argument("--max-len", type=int, default=2046)
    ap.add_argument("--glob", default="*.fasta")
    ap.add_argument("--log-every", type=int, default=2000)
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO,
                        format=f"%(asctime)s [w{args.shard}] %(message)s")
    log = logging.getLogger("embed")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    all_fastas = sorted(args.fasta_dir.glob(args.glob))
    mine = [f for i, f in enumerate(all_fastas) if i % args.nshards == args.shard]
    log.info("model=%s | %d/%d proteomes assigned to this shard", args.model, len(mine), len(all_fastas))

    if not torch.cuda.is_available():
        raise RuntimeError("CUDA not available.")
    model, ESMProtein, LogitsConfig, struct_vocabs = load_model(args.model)
    log.info("model loaded | capturing SASA+SS8: %s", struct_vocabs is not None)

    for fasta in mine:
        out = args.out_dir / f"{fasta.stem}.npz"
        if out.exists():
            log.info("SKIP %s (done)", fasta.stem)
            continue
        t0 = time.perf_counter()
        n = embed_proteome(model, ESMProtein, LogitsConfig, fasta, out,
                           args.max_len, log, args.log_every, struct_vocabs)
        dt = time.perf_counter() - t0
        log.info("DONE %s | %d proteins in %.0fs (%.1f prot/s) -> %s",
                 fasta.stem, n, dt, n / dt if dt else 0, out.name)

    log.info("shard %d complete", args.shard)


if __name__ == "__main__":
    main()
