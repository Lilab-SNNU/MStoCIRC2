from __future__ import annotations

import logging
from pathlib import Path

import numpy as np

log = logging.getLogger(__name__)


def _load_models(torch):
    models = []
    for i in range(1, 6):
        with np.load(Path(__file__).with_name(f"translationai_{i}.npz"), allow_pickle=False) as f:
            weights = {k: torch.from_numpy(f[k]) for k in f.files}
        models.append(weights)
    return models


def _predict(torch, x, lengths, weights):
    ops = torch.nn.functional

    def conv(z, number, dilation=1):
        key = f"conv1d_{number}_"
        return ops.conv1d(z, weights[key + "w"], weights[key + "b"], dilation=dilation)

    hidden = conv(x, 1)
    skip = conv(hidden, 2)
    width = x.shape[-1]
    for block, (kernel, dilation) in enumerate(((26, 1), (26, 2), (36, 5))):
        span = (kernel - 1) * dilation
        pos = torch.arange(-(span // 2), width + span - span // 2)[None, :] % lengths[:, None]
        gather = pos[:, None, :].expand(-1, hidden.shape[1], -1)
        for unit in range(4):
            z = hidden
            for step in range(2):
                n = 2 * unit + step
                name = f"batch_normalization_{8 * block + n + 1}_"
                z = ops.batch_norm(
                    z,
                    weights[name + "moving_mean"],
                    weights[name + "moving_variance"],
                    weights[name + "gamma"],
                    weights[name + "beta"],
                    eps=0.001,
                )
                z = torch.gather(torch.relu(z), 2, gather)
                z = conv(z, 3 + 9 * block + n, dilation)
            hidden = hidden + z
        skip = skip + conv(hidden, 11 + 9 * block)
    return torch.softmax(conv(skip, 30), dim=1)[:, 2, :]


def score_sites(requests):
    if not requests:
        return {}
    import torch

    by_circle = {}
    for seq, pos in requests:
        by_circle.setdefault(seq, set()).add(pos)
    ordered = sorted(by_circle, key=lambda s: (len(s), s))
    table = np.zeros((256, 4), dtype=np.float32)
    table[list(b"ACGT")] = np.eye(4, dtype=np.float32)
    result = {}
    threads = torch.get_num_threads()
    try:
        torch.set_num_threads(min(threads, 12))
        with torch.inference_mode():
            models = _load_models(torch)
            i = 0
            while i < len(ordered):
                n = max(1, min(256, 32768 // len(ordered[i])))
                batch = ordered[i : i + n]
                width = len(batch[-1])
                lengths = torch.tensor([len(s) for s in batch])
                buf = np.zeros((len(batch), width), dtype=np.uint8)
                for row, seq in enumerate(batch):
                    buf[row, : len(seq)] = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
                x = torch.from_numpy(table[buf]).transpose(1, 2).contiguous()
                probs = torch.stack([_predict(torch, x, lengths, m) for m in models]).mean(0).numpy()
                for row, seq in enumerate(batch):
                    for pos in by_circle[seq]:
                        result[seq, pos] = float(probs[row, pos])
                i += len(batch)
                if i == len(ordered) or i // 1000 != (i - len(batch)) // 1000:
                    log.info("TranslationAI: %d/%d distinct circular sequences", i, len(ordered))
    finally:
        torch.set_num_threads(threads)
    if not all(np.isfinite(s) for s in result.values()):
        raise ValueError("Non-finite TranslationAI score.")
    return result
