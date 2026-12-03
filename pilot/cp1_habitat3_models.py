#!/usr/bin/env python3
"""Clean PyTorch loaders for Habitat #3 models (Puffin & ProCapNet fold_3)
and exact Vo Ngoc et al. (2020, Nature, PMC7501168) HARPE SCP1m construct builder.
"""
from pathlib import Path
import numpy as np
import torch
from torch import nn

ROOT = Path("/home/oliver/code/weft-audit")

# Exact Vo Ngoc et al. (2020, Nature, PMC7501168) / Juven-Gershon et al. (2006) SCP1m core promoter:
#   -80..-71: GGGGCGGGGC (Sp1 GC-box #1)
#   -51..-42: GGGGCGGGGC (Sp1 GC-box #2)
#   -41..-37: GGTAC (KpnI junction into -36)
#   -36..-1 : GTACTT + mTATA (CGCGAG, abolishing -30..-25 ATATAA) + GGGG + GTGGGGGCGC + GTTCGTCCTC
#   +1..+16 : AGTCGCGATCGAACAC  (A+1 in canonical Inr TC|AGTC at -2..+4)
#   +17..+35: <19-nt HARPE DPR variable sequence> (WT SCP1: T[CGAGC]CGAGC[AGACGTG]C; +18..+22 MTE, +28..+34 DPE)
#   +36..+45: CTACGGACCG
#   +46..   : GACGTC (AatII) + TTTTTTT (Pol III terminator) + ACACGTCTGAACTCCAGTCAC (RT primer comp)
_SP1_AND_UPSTREAM_80 = (
    "GGGGCGGGGC"           # -80..-71 (10 bp, Sp1 #1)
    "CCTGACTGGACGCATGCTG"  # -70..-52 (19 bp, neutral spacer w/ mutated upstream TATA-like motif)
    "GGGGCGGGGC"           # -51..-42 (10 bp, Sp1 #2)
    "GGTAC"                # -41..-37 (5 bp, KpnI flank)
    "GTACTTCGCGAGGGGG"     # -36..-21 (16 bp, SCP1m mutTATA)
    "GTGGGGGCGC"           # -20..-11 (10 bp)
    "GTTCGTCCTC"           # -10..-1  (10 bp; -2..-1 = TC of Inr)
)
assert len(_SP1_AND_UPSTREAM_80) == 80

_TSS_TO_16 = "AGTCGCGATCGAACAC"  # +1..+16 (16 bp; +1..+4 = AGTC of Inr)
assert len(_TSS_TO_16) == 16

_DOWNSTREAM_36_PLUS = (
    "CTACGGACCG"             # +36..+45 (10 bp)
    "GACGTC"                 # +46..+51 (AatII)
    "GCTAGCATGC"             # +52..+61 (10 bp spacer)
    "TTTTTTT"                # +62..+68 (Pol III terminator)
    "CGATC"                  # +69..+73
    "ACACGTCTGAACTCCAGTCAC"  # +74..+94 (RT primer complement)
)


def _neutral_backbone(length: int, seed: int) -> str:
    """Fixed deterministic 50%-GC motif-depleted plasmid backbone padding (identical for all sequences)."""
    rng = np.random.default_rng(seed)
    bases = np.array(list("ACGT"))
    # Avoid creating spurious TATA / Sp1 / Inr / YY1 hits by sampling balanced random DNA with fixed seed
    seq = "".join(rng.choice(bases, size=length).tolist())
    # Scrub any accidental TATAAA / GGGCGG / CCGCCC
    for bad, rep in [("TATAAA", "TACAGA"), ("TTTATA", "TCTGTA"), ("GGGCGG", "GGACCG"), ("CCGCCC", "CGGTCC")]:
        seq = seq.replace(bad, rep)
    return seq


def build_harpe_constructs(seq19_list: list[str], total_len: int = 2114) -> tuple[str, str, int]:
    """Return (fixed_left_flank, fixed_right_flank, tss_idx) such that:
    full_seq = fixed_left_flank + seq19 + fixed_right_flank
    has exact length `total_len` and A+1 TSS at `tss_idx = total_len // 2`.
    """
    tss_idx = total_len // 2
    need_up_before_80 = tss_idx - 80
    assert need_up_before_80 >= 0
    left_pad = _neutral_backbone(need_up_before_80, seed=20200910)
    fixed_left = left_pad + _SP1_AND_UPSTREAM_80 + _TSS_TO_16
    assert len(fixed_left) == tss_idx + 16

    rem_right = total_len - (len(fixed_left) + 19)
    assert rem_right >= len(_DOWNSTREAM_36_PLUS)
    right_pad = _neutral_backbone(rem_right - len(_DOWNSTREAM_36_PLUS), seed=20200911)
    fixed_right = _DOWNSTREAM_36_PLUS + right_pad
    assert len(fixed_left) + 19 + len(fixed_right) == total_len
    return fixed_left, fixed_right, tss_idx


_LUT = np.full(128, 4, dtype=np.int8)
for _ch, _idx in (("A", 0), ("C", 1), ("G", 2), ("T", 3), ("a", 0), ("c", 1), ("g", 2), ("t", 3)):
    _LUT[ord(_ch)] = _idx
_OH = np.array(
    [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [0, 0, 0, 0]],
    dtype=np.float32,
)


def one_hot_batch_acgt(seqs: list[str]) -> np.ndarray:
    """Return float32 array of shape (B, 4, L) in ACGT channel order."""
    n = len(seqs)
    L = len(seqs[0])
    raw = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(n, L)
    idx = _LUT[raw]
    oh = _OH[idx]  # (B, L, 4)
    return np.transpose(oh, (0, 2, 1)).copy()


class PuffinModel(nn.Module):
    """Exact PyTorch implementation of jzhoulab/puffin (Dudnyk et al. Science 2024)
    using standard nn.Conv1d in place of torch_fftconv.FFTConv1d (mathematically identical cross-correlation).
    Output channels: 0=FANTOM_CAGE+, 1=ENCODE_CAGE+, 2=ENCODE_RAMPAGE+, 3=GRO_CAP+, 4=PRO_CAP+,
                     5=PRO_CAP-, 6=GRO_CAP-, 7=ENCODE_RAMPAGE-, 8=ENCODE_CAGE-, 9=FANTOM_CAGE-.
    """

    def __init__(self, weights_path: Path | None = None):
        super().__init__()
        self.conv = nn.Conv1d(4, 10, kernel_size=51, padding=25)
        self.conv_inr = nn.Conv1d(4, 10, kernel_size=15, padding=7)
        self.conv_sim = nn.Conv1d(4, 32, kernel_size=3, padding=1)
        self.activation = nn.Softplus()
        self.softplus = nn.Softplus()
        self.deconv = nn.Conv1d(20, 10, kernel_size=601, padding=300)
        self.deconv_sim = nn.Conv1d(64, 10, kernel_size=601, padding=300)
        self.deconv_inr = nn.ConvTranspose1d(20, 10, kernel_size=15, padding=7)
        self.scaler = nn.Parameter(torch.ones(1))
        self.scaler2 = nn.Parameter(torch.ones(1))
        if weights_path is None:
            weights_path = ROOT / "data/raw/models/puffin/resources/puffin.pth"
        sd = torch.load(weights_path, map_location="cpu", weights_only=False)
        self.load_state_dict(sd, strict=True)
        self.eval()

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        y = torch.cat([self.conv(x), self.conv(x.flip([1, 2])).flip([2])], dim=1)
        y_sim = torch.cat([self.conv_sim(x), self.conv_sim(x.flip([1, 2])).flip([2])], dim=1)
        y_inr = torch.cat([self.conv_inr(x), self.conv_inr(x.flip([1, 2])).flip([2])], dim=1)
        yact = self.activation(y)
        y_sim_act = self.activation(y_sim)
        y_inr_act = self.activation(y_inr)
        return self.softplus(self.deconv(yact) + self.deconv_inr(y_inr_act) + self.deconv_sim(y_sim_act))


class ProCapNetModel(nn.Module):
    """Exact PyTorch architecture of kundajelab/ProCapNet (BPNet_strand_merged_umap.Model)."""

    def __init__(self, n_filters=512, n_layers=8, n_outputs=2, trimming=(2114 - 1000) // 2):
        super().__init__()
        self.n_filters = n_filters
        self.n_layers = n_layers
        self.n_outputs = n_outputs
        self.trimming = trimming
        self.iconv = nn.Conv1d(4, n_filters, kernel_size=21, padding=10)
        self.rconvs = nn.ModuleList([
            nn.Conv1d(n_filters, n_filters, kernel_size=3, padding=2 ** i, dilation=2 ** i)
            for i in range(1, n_layers + 1)
        ])
        self.deconv_kernel_size = 75
        self.fconv = nn.Conv1d(n_filters, n_outputs, kernel_size=self.deconv_kernel_size)
        self.relus = nn.ModuleList([nn.ReLU() for _ in range(n_layers + 1)])
        self.linear = nn.Linear(n_filters, 1)

    def forward(self, X: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        start, end = self.trimming, X.shape[2] - self.trimming
        X = self.relus[0](self.iconv(X))
        for i in range(self.n_layers):
            X = torch.add(X, self.relus[i + 1](self.rconvs[i](X)))
        X = X[:, :, start - self.deconv_kernel_size // 2 : end + self.deconv_kernel_size // 2]
        y_profile = self.fconv(X)
        y_counts = self.linear(torch.mean(X, dim=2)).reshape(X.shape[0], 1)
        return y_profile, y_counts

    def log_softmax(self, y_profile: torch.Tensor) -> torch.Tensor:
        b = y_profile.shape[0]
        return nn.LogSoftmax(dim=-1)(y_profile.reshape(b, -1)).reshape(b, self.n_outputs, -1)
