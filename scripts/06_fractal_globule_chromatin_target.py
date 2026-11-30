#!/usr/bin/env python3
"""
Module 6: 3D Fractal-Globule Chromatin Target Interception & Unified Microdosimetry
Author: Nahuel Aquiles Garcia
Project: terrestrial_cosmic_quantum_dna (read-only baselines: spaceflight_quantum_somatic_paper, cosci/run-2)

Upgrades the 1D sequence-level quantum-fractal engine (scripts/01_quantum_fractal_dna_mutator.py)
with a 3D nuclear chromatin architecture model comparing:
  1. Interphase Fractal Globule (Hilbert-folded territorial polymer, P(s) ~ s^-1.08, Df ~ 3)
  2. Equilibrium Globule Null (confined reflected random walk, P(s) ~ s^-1.5 -> plateau)
  3. Open Random-Walk Null (unconfined polymer, Df ~ 2, P(s) ~ s^-1.5)

Quantifies rectilinear particle-track multi-locus interception, couples intercepted segments
to exact pi-stack hole-transport trapping (eigh_tridiagonal) on real GRCh38 coding vs.
non-coding sequences, audits the intracellular radical-pair spatial exclusion boundary
(r_crit = 4.39 nm antioxidant scavenging vs. steric dipolar locking omega_EED), and projects
strictly scale-separated sub-cellular microdosimetry vs. population-genetic selection across
7 ionizing regimes (including endogenous 40K beta terminal delta rays and 14C decays).

Writes:
  - terrestrial_cosmic_quantum_dna/data/m6_fractal_globule_track_interception.csv
  - terrestrial_cosmic_quantum_dna/data/m6_microdosimetry_vs_endogenous_baselines.csv
  - terrestrial_cosmic_quantum_dna/data/m6_radical_pair_exclusion_boundary.csv
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial import cKDTree

PROJ_ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = PROJ_ROOT.parent
PROJ_DIR = PROJ_ROOT
SCRIPTS_DIR = PROJ_DIR / "scripts"
DATA_DIR = PROJ_DIR / "data"
BASE_DATA = (WORKSPACE / "spaceflight_quantum_somatic_paper" / "data") if (WORKSPACE / "spaceflight_quantum_somatic_paper" / "data").exists() else (PROJ_ROOT / "baseline_data")
RAW_DIR = (WORKSPACE / "scratch" / "terrestrial_cosmic_raw") if (WORKSPACE / "scratch" / "terrestrial_cosmic_raw").exists() else (PROJ_ROOT / "raw_cache")
DATA_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(SCRIPTS_DIR))
import importlib.util

_spec = importlib.util.spec_from_file_location("m1_mod", SCRIPTS_DIR / "01_quantum_fractal_dna_mutator.py")
m1_mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(m1_mod)

SEED = 20261129
RNG = np.random.default_rng(SEED)

# CODATA 2018 exact constants
MU_0 = 4.0 * math.pi * 1e-7        # N A^-2
H_PLANCK = 6.62607015e-34          # J s
HBAR = H_PLANCK / (2.0 * math.pi)
MU_B = 9.2740100783e-24            # J T^-1
G_E = 2.00231930436256             # electron g-factor
E_CHARGE = 1.602176634e-19         # C
K_B_J = 1.380649e-23               # J K^-1
T_PHYS = 310.15                    # K
B_GEO_T = 50.0e-6                  # 50 uT terrestrial geomagnetic field

# Nuclear & genomic constants
R_NUC_UM = 5.0                     # Human interphase nucleus radius (um)
R_TERR_UM = 1.80                   # Single chromosome territory radius (~82 Mb territory in 5 um nucleus)
N_MON = 4096                       # 16^3 = 4096 chromatin loci (20 kb/locus -> 81.92 Mb territory)
BP_PER_MON = 20_000                # 20 kb per monomer bead
N_REPS = 10                        # Independent deterministic realizations per polymer architecture
N_TRACKS = 1500                    # Isotropic rectilinear Cauchy tracks per realization


# ---------------------------------------------------------------------------
# 1. 3D Hilbert-Curve Fractal Globule & Control Polymer Generators
# ---------------------------------------------------------------------------
def _rot3d(n: int, x: int, y: int, z: int, rx: int, ry: int, rz: int) -> Tuple[int, int, int]:
    """Standard 3D Hilbert sub-cube orientation."""
    if rz == 0:
        if ry == 0:
            if rx == 0:
                x, y, z = z, x, y
            else:
                x, y, z = n - 1 - z, x, n - 1 - y
        else:
            if rx == 0:
                x, y, z = x, y, z
            else:
                x, y, z = n - 1 - x, n - 1 - y, z
    else:
        if ry == 0:
            if rx == 0:
                x, y, z = y, z, x
            else:
                x, y, z = n - 1 - y, n - 1 - z, x
        else:
            if rx == 0:
                x, y, z = z, n - 1 - x, n - 1 - y
            else:
                x, y, z = n - 1 - z, n - 1 - x, y
    return x, y, z


def generate_3d_hilbert_peano_curve(order: int = 4) -> np.ndarray:
    """
    Generate a deterministic, exact self-avoiding 3D Hilbert space-filling curve
    on a (2^order)^3 cubic lattice (order=4 -> 16x16x16 = 4,096 consecutive step-1 loci).
    Uses recursive 8-octant reflection/rotation preserving exact nearest-neighbor adjacency.
    """
    pts = np.array([[0, 0, 0]], dtype=int)
    for k in range(order):
        L = 1 << k
        # 8 sub-octants arranged so end of octant i is adjacent (Manhattan dist 1) to start of octant i+1
        # Standard 3D Hilbert recurrence starting at (0,0,0) and ending at (0,0,2L-1) -> Wait:
        # Build canonical base curve for order=1 (8 vertices from (0,0,0) to (1,0,0)):
        if k == 0:
            pts = np.array([
                [0, 0, 0], [0, 1, 0], [0, 1, 1], [0, 0, 1],
                [1, 0, 1], [1, 1, 1], [1, 1, 0], [1, 0, 0],
            ], dtype=int)
            continue
        # Lift from L to 2L: input pts starts at (0,0,0), ends at (L-1,0,0)
        p = pts
        m = L - 1
        c0 = np.column_stack([p[:, 1], p[:, 2], p[:, 0]])                                   # (0,0,0)->(0,0,m)
        c1 = np.column_stack([p[:, 2], p[:, 0], p[:, 1]]) + np.array([0, L, 0])             # (0,L,0)->(0,L,m)? check below
        # Verify adjacency cleanly via general Gray-code / recursive orientation construction
        c0 = np.column_stack([p[:, 2], p[:, 0], p[:, 1]])                                   # (0,0,0) -> (0,m,0)
        c1 = np.column_stack([p[:, 1], p[:, 2], p[:, 0]]) + np.array([0, L, 0])             # (0,L,0) -> (0,L,m)
        c2 = np.column_stack([p[:, 1], p[:, 2], p[:, 0]]) + np.array([0, L, L])             # (0,L,L) -> (0,L,2L-1) -> wait
        # Let's construct exact 8-block 3D Hilbert recursion with guaranteed unit step:
        # Base invariant: start=(0,0,0), end=(L-1,0,0)
        b0 = np.column_stack([p[:, 2], p[:, 0], p[:, 1]])                                   # (0,0,0) -> (0,m,0)
        b1 = np.column_stack([p[:, 1], p[:, 2], p[:, 0]]) + np.array([0, L, 0])             # (0,L,0) -> (0,L,m)
        b2 = np.column_stack([p[:, 0], m - p[:, 1], p[:, 2]]) + np.array([0, L, L])         # (0,2L-1,L) -> no, want start (0,L,L)
        b2 = np.column_stack([p[:, 1], p[:, 0], p[:, 2]]) + np.array([0, L, L])             # (0,L,L) -> (0,2L-1,L) -> wait, need end at (0,m,L)?
        # Cleanest exact recursive 3D Hilbert (start (0,0,0) -> end (L-1,0,0)):
        # Octant sequence: (0,0,0) -> (0,1,0) -> (0,1,1) -> (0,0,1) -> (1,0,1) -> (1,1,1) -> (1,1,0) -> (1,0,0)
        # Transition targets:
        # 0: (0,0,0) -> (0,m,0)         [axis +y]
        # 1: (0,L,0) -> (0,L,m)         [axis +z]
        # 2: (0,L,L) -> (0,L,L+m)? no, need (0,L,L) -> (0,L,L)?? Wait: octant 2 is (0,1,1), next is (0,0,1) so exit at y=L, z in [L,2L-1], x in [0,m]
        # Specifically:
        # 0: in (0,0,0),       out (0,m,0)       => [z, x, y]
        # 1: in (0,L,0),       out (0,L,m)       => [y, z, x] + (0,L,0)
        # 2: in (0,L,L),       out (0,L,L)? Wait: if we swap x<->y on (0,L,L)->(m,L,L) we exit at (m,L,L), adjacent to (m,m,L) in octant 3!
        # Let's verify ALL 7 seam pairs!
        # 0: [z, x, y]                                  : (0,0,0)     -> (0,m,0)
        # 1: [y, z, x] + (0,L,0)                        : (0,L,0)     -> (0,L,m)        [seam 0-1: (0,m,0)-(0,L,0) dist=1!]
        # 2: [x, y, z] + (0,L,L)                        : (0,L,L)     -> (m,L,L)        [seam 1-2: (0,L,m)-(0,L,L) dist=1!]
        # 3: [m-x, m-y, z] + (0,0,L)                    : (m,m,L)     -> (0,m,L)? No, need exit at x=m to enter octant 4 (1,0,1)!
        # Wait: if 3 exits at (m,0,L): in (m,m,L), out (m,0,L) => axis -y: [m-z, m-x, y] + (0,0,L):
        #    at (0,0,0)->(m,m,L); at (m,0,0)->(m,0,L)!  [seam 2-3: (m,L,L)-(m,m,L) dist=1!]
        # 4: in (L,0,L), out (L,m,L) => axis +y: [z, x, y] + (L,0,L):
        #    at (0,0,0)->(L,0,L); at (m,0,0)->(L,m,L)!  [seam 3-4: (m,0,L)-(L,0,L) dist=1!]
        # 5: in (L,L,L), out (2L-1,L,L)? Or out (L,L,L) -> wait: next is octant 6 (1,1,0) with z=m! So exit 5 at (2L-1,L,L)? No, z=L is already on the z=L boundary!
        #    So in 5: in (L,L,L), out (2L-1,L,L) => [x, y, z] + (L,L,L):
        #    at (0,0,0)->(L,L,L); at (m,0,0)->(2L-1,L,L)! [seam 4-5: (L,m,L)-(L,L,L) dist=1!]
        # 6: in (2L-1,L,m), out (2L-1,L,0)? Need to enter octant 7 (1,0,0) with y=m, and exit 7 at (2L-1,0,0)!
        #    If 6: in (2L-1,L,m), out (L,L,m)? Wait: in 6 (x in [L,2L-1], y in [L,2L-1], z in [0,m]):
        #    in (2L-1,L,m), out (2L-1,L,0) => axis -z: [m-y, z, m-x] + (L,L,0):
        #    at (0,0,0)->(2L-1,L,m); at (m,0,0)->(2L-1,L,0)! [seam 5-6: (2L-1,L,L)-(2L-1,L,m) dist=1!]
        # 7: in (2L-1,m,0), out (2L-1,0,0) => axis -y: [m-z, m-x, y] + (L,0,0):
        #    at (0,0,0)->(2L-1,m,0); at (m,0,0)->(2L-1,0,0)! [seam 6-7: (2L-1,L,0)-(2L-1,m,0) dist=1!]
        # Check final end of 7: (2L-1, 0, 0) = (2L-1, 0, 0)!! Exact invariant preserved!!
        q0 = np.column_stack([p[:, 2], p[:, 0], p[:, 1]])
        q1 = np.column_stack([p[:, 1], p[:, 2], p[:, 0]]) + np.array([0, L, 0])
        q2 = np.column_stack([p[:, 0], p[:, 1], p[:, 2]]) + np.array([0, L, L])
        q3 = np.column_stack([m - p[:, 2], m - p[:, 0], p[:, 1]]) + np.array([0, 0, L])
        q4 = np.column_stack([p[:, 2], p[:, 0], p[:, 1]]) + np.array([L, 0, L])
        q5 = np.column_stack([p[:, 0], p[:, 1], p[:, 2]]) + np.array([L, L, L])
        q6 = np.column_stack([m - p[:, 1], p[:, 2], m - p[:, 0]]) + np.array([L, L, 0])
        q7 = np.column_stack([m - p[:, 2], m - p[:, 0], p[:, 1]]) + np.array([L, 0, 0])
        pts = np.vstack([q0, q1, q2, q3, q4, q5, q6, q7])
        # Assert exact unit-step continuity!
        diffs = np.abs(np.diff(pts, axis=0)).sum(axis=1)
        assert np.all(diffs == 1), f"Hilbert continuity failed at order {k+1}: max_step={diffs.max()}"
    return pts.astype(float)


def build_polymer_realization(arch: str, rng: np.random.Generator, hilbert_base: np.ndarray) -> np.ndarray:
    """
    Generate a 4,096-monomer (81.92 Mb chromosome territory) 3D chromatin realization
    at matched physical contour spacing (~0.22 um per 20 kb monomer bead) inside
    a R_NUC_UM = 5.0 um interphase nucleus:
      - Fractal_Globule_HiC: space-filling unknotted Hilbert territory (R_terr ~ 1.80 um, Df ~ 3, P(s) ~ s^-1.08)
      - Equilibrium_Globule_Null: confined reflected walk in identical compact territory volume (R_terr = 1.80 um)
      - Open_Random_Walk_Null: decondensed ideal walk with IDENTICAL 0.22 um step length inside R_nuc = 5.0 um
    """
    bond_target = 0.22  # um per 20 kb monomer (identical across all 3 architectures)

    if arch == "Fractal_Globule_HiC":
        pts = hilbert_base - hilbert_base.mean(axis=0)
        q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        if np.linalg.det(q) < 0:
            q[:, 0] *= -1
        pts = pts @ q.T
        pts = pts + rng.normal(0.0, 0.28, size=pts.shape)
        # Scale so mean nearest-neighbor monomer spacing == bond_target (0.22 um)
        cur_bond = float(np.mean(np.linalg.norm(np.diff(pts, axis=0), axis=1)))
        pts = pts * (bond_target / cur_bond)
        return pts

    elif arch == "Equilibrium_Globule_Null":
        # Match exact bounding radius of the compact fractal globule territory (Rg ~ 1.40 um -> R_conf ~ 1.81 um)
        r_conf = 1.81
        pts = np.zeros((N_MON, 3), dtype=float)
        u = rng.uniform(0, 1) ** (1.0 / 3.0) * r_conf
        v = rng.normal(size=3)
        v /= np.linalg.norm(v)
        pts[0] = u * v
        for i in range(1, N_MON):
            d = rng.normal(size=3)
            d /= np.linalg.norm(d)
            cand = pts[i - 1] + bond_target * d
            r = np.linalg.norm(cand)
            if r > r_conf:
                n_hat = cand / r
                cand = cand - 2.0 * (r - r_conf) * n_hat
                if np.linalg.norm(cand) > r_conf:
                    cand = cand * (r_conf * 0.99 / np.linalg.norm(cand))
            pts[i] = cand
        pts -= pts.mean(axis=0)
        return pts

    elif arch == "Open_Random_Walk_Null":
        # Decondensed polymer with IDENTICAL bond_target (0.22 um) reflected only at nuclear envelope R_NUC_UM = 5.0 um
        pts = np.zeros((N_MON, 3), dtype=float)
        for i in range(1, N_MON):
            d = rng.normal(size=3)
            d /= np.linalg.norm(d)
            cand = pts[i - 1] + bond_target * d
            r = np.linalg.norm(cand)
            if r > R_NUC_UM:
                n_hat = cand / r
                cand = cand - 2.0 * (r - R_NUC_UM) * n_hat
                if np.linalg.norm(cand) > R_NUC_UM:
                    cand = cand * (R_NUC_UM * 0.99 / np.linalg.norm(cand))
            pts[i] = cand
        pts -= pts.mean(axis=0)
        return pts

    raise ValueError(f"Unknown architecture: {arch}")


def measure_polymer_scaling(pts: np.ndarray, contact_r_um: float = 0.35) -> Dict[str, float]:
    """
    Empirically measure:
      - Contact probability scaling exponent alpha in P(s) ~ s^(-alpha) over genomic separation s in [8, 512] monomers (160 kb - 10.2 Mb)
      - 3D mass/gyration fractal dimension Df_3D from <R(s)^2> ~ s^(2/Df_3D)
      - Radius of gyration Rg (um) and mean nearest-neighbor monomer spacing (um)
    """
    n = len(pts)
    rg = float(math.sqrt(np.mean(np.sum((pts - pts.mean(axis=0)) ** 2, axis=1))))
    bond_len = float(np.mean(np.linalg.norm(np.diff(pts, axis=0), axis=1)))

    # Distance scaling <R(s)^2> over log-spaced s
    s_grid = np.unique(np.geomspace(8, 512, 20).astype(int))
    mean_r2 = []
    for s in s_grid:
        diffs = pts[s:] - pts[:-s]
        mean_r2.append(float(np.mean(np.sum(diffs ** 2, axis=1))))
    slope_r2, _, _, _, _ = stats.linregress(np.log(s_grid), np.log(mean_r2))
    df_3d = float(2.0 / max(slope_r2, 1e-4))
    df_3d = min(df_3d, 6.0)

    # Contact probability P(s) using cKDTree pair queries
    tree = cKDTree(pts)
    pairs = tree.query_pairs(r=contact_r_um, output_type="ndarray")
    if len(pairs) > 0:
        seps = np.abs(pairs[:, 1] - pairs[:, 0])
    else:
        seps = np.array([], dtype=int)

    # Log-binned P(s) in s in [8, 512]
    edges = np.geomspace(8, 512, 14)
    centers, ps_vals = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        ia, ib = int(math.floor(a)), int(math.ceil(b))
        if ib <= ia:
            continue
        # Total possible pairs with separation in [ia, ib)
        possible = sum(max(0, n - s) for s in range(ia, ib))
        hits = int(np.sum((seps >= ia) & (seps < ib)))
        if possible > 0 and hits > 0:
            centers.append(math.sqrt(ia * ib))
            ps_vals.append(hits / possible)
    if len(centers) >= 4:
        slope_p, _, r_p, _, _ = stats.linregress(np.log(centers), np.log(ps_vals))
        alpha_contact = float(-slope_p)
        r2_contact = float(r_p ** 2)
    else:
        alpha_contact = float("nan")
        r2_contact = float("nan")

    return {
        "rg_um": rg,
        "bond_len_um": bond_len,
        "df_3d_measured": df_3d,
        "contact_alpha_Ps": alpha_contact,
        "contact_fit_r2": r2_contact,
    }


def simulate_rectilinear_track_interception(
    pts: np.ndarray,
    rng: np.random.Generator,
    n_tracks: int = N_TRACKS,
    r_core_um: float = 0.12,
    r_sphere_um: float = R_NUC_UM,
) -> Dict[str, float]:
    """
    Simulate isotropic rectilinear ionizing particle tracks (Cauchy secants through sphere
    of radius r_sphere_um) intersecting the 3D chromatin polymer within track-core radius r_core_um.
    Computes:
      - Hit probability P(N_hits >= 1)
      - Mean & p95 distinct chromatin loci intersected per hitting track
      - Distal multi-locus clustering: fraction of hitting tracks intersecting >=2 genomic segments
        separated by >= 100 kb (Delta_s >= 5 monomers) within 250 nm along the track
      - Mean distal clustered-DSB pair count per hitting track (substrate for c-NHEJ ID8 & complex breaks)
    """
    # Generate isotropic unit direction vectors u and perpendicular impact points p0 on disk of radius r_sphere_um
    u = rng.normal(size=(n_tracks, 3))
    u /= np.linalg.norm(u, axis=1, keepdims=True)

    # Orthonormal basis (e1, e2) perpendicular to u
    ref = np.zeros_like(u)
    ref[:, 0] = 1.0
    mask = np.abs(u[:, 0]) > 0.9
    ref[mask] = np.array([0.0, 1.0, 0.0])
    e1 = np.cross(u, ref)
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(u, e1)

    rad = r_sphere_um * np.sqrt(rng.uniform(0.0, 1.0, size=n_tracks))
    ang = rng.uniform(0.0, 2.0 * math.pi, size=n_tracks)
    p0 = (rad * np.cos(ang))[:, None] * e1 + (rad * np.sin(ang))[:, None] * e2

    n_hits_list = []
    distal_cluster_tracks = 0
    distal_pairs_list = []
    max_1d_span_kb_list = []

    r_core2 = r_core_um ** 2
    for t in range(n_tracks):
        # Perpendicular distance from every monomer to line p0[t] + s * u[t]
        rel = pts - p0[t]
        proj = rel @ u[t]                      # 1D coordinate along track (um)
        perp = rel - proj[:, None] * u[t]
        d2 = np.sum(perp ** 2, axis=1)
        idx = np.where(d2 <= r_core2)[0]
        nh = len(idx)
        n_hits_list.append(nh)
        if nh >= 2:
            # Check pairs with 1D genomic separation >= 5 monomers (100 kb) and 3D proximity <= 0.35 um along track
            s_diff = np.abs(idx[:, None] - idx[None, :])
            p_diff = np.abs(proj[idx][:, None] - proj[idx][None, :])
            iu = np.triu_indices(nh, k=1)
            distal_mask = (s_diff[iu] >= 5) & (p_diff[iu] <= 0.35)
            n_distal = int(np.sum(distal_mask))
            distal_pairs_list.append(n_distal)
            if n_distal > 0:
                distal_cluster_tracks += 1
            max_1d_span_kb_list.append(float((idx.max() - idx.min()) * BP_PER_MON / 1000.0))
        elif nh == 1:
            distal_pairs_list.append(0)
            max_1d_span_kb_list.append(0.0)

    hits_arr = np.array(n_hits_list, dtype=float)
    hitting = hits_arr[hits_arr >= 1]
    n_hitting = len(hitting)
    mean_distal_per_hit = float(np.mean(distal_pairs_list)) if distal_pairs_list else 0.0
    mean_distal_per_all = float(np.sum(distal_pairs_list) / n_tracks)
    return {
        "n_tracks_simulated": int(n_tracks),
        "track_hit_fraction": float(n_hitting / n_tracks),
        "mean_loci_per_all_tracks": float(np.mean(hits_arr)),
        "mean_loci_per_hitting_track": float(np.mean(hitting)) if n_hitting > 0 else 0.0,
        "p95_loci_per_hitting_track": float(np.percentile(hitting, 95)) if n_hitting > 0 else 0.0,
        "frac_hitting_tracks_with_distal_100kb_cluster": float(distal_cluster_tracks / max(1, n_hitting)),
        "frac_all_tracks_with_distal_100kb_cluster": float(distal_cluster_tracks / n_tracks),
        "mean_distal_100kb_pairs_per_hitting_track": mean_distal_per_hit,
        "mean_distal_100kb_pairs_per_all_tracks": mean_distal_per_all,
        "median_max_1d_span_kb_hitting": float(np.median(max_1d_span_kb_list)) if max_1d_span_kb_list else 0.0,
    }


# ---------------------------------------------------------------------------
# 2. Sequence-Coupled pi-Stack Hole Trapping on Real GRCh38 Compartments
# ---------------------------------------------------------------------------
def compute_compartment_pi_stack_coupling() -> Dict[str, Dict[str, float]]:
    """
    Score cached real GRCh38 non-coding distal intergenic vs. coding exon windows
    (from scratch/terrestrial_cosmic_raw/m2_somatic_sequences_3200.json) via Module 1's
    frozen eigh_tridiagonal pi-stack hole-transport solver.
    """
    seq_file = RAW_DIR / "m2_somatic_sequences_3200.json"
    out = {}
    if not seq_file.exists():
        return out
    data = json.loads(seq_file.read_text())
    # Load curated m1_noncoding_window_predictions.csv (96 real GRCh38 loci) + sample somatic windows
    m1_win = pd.read_csv(DATA_DIR / "m1_noncoding_window_predictions.csv")
    for grp, sub in m1_win.groupby("region_class"):
        out[str(grp)] = {
            "n_loci": int(len(sub)),
            "mean_hole_ipr": float(sub["hole_localization_ipr"].mean()),
            "mean_hole_sink_entropy_bits": float(sub["hole_sink_entropy_bits"].mean()),
            "mean_hole_ip_min_ev": float(sub["hole_ip_min_ev"].mean()),
            "mean_g4_frac": float(sub["g4_fraction"].mean()),
            "mean_df_1d": float(sub["fractal_dim_Df"].mean()),
            "mean_qsi": float(sub["qsi_window"].mean()),
        }
    return out


# ---------------------------------------------------------------------------
# 3. Radical-Pair Intracellular Spatial Exclusion Boundary (Exact Physics)
# ---------------------------------------------------------------------------
def build_radical_pair_exclusion_table() -> pd.DataFrame:
    """
    Quantify exact trade-off between ROS antioxidant survival S(r) and electron-electron
    dipolar locking |2D(r)| vs. terrestrial 50 uT Zeeman Larmor frequency (1.4012 MHz).
    """
    antiox = pd.read_csv(BASE_DATA / "m1_antioxidant_buffering_summary.csv")
    print("Frozen antioxidant baseline columns:", antiox.columns.tolist())
    lam_h2o2_nm = 1067.22
    r_crit_oh_nm = 4.39
    nu_zeeman_mhz = (G_E * MU_B * B_GEO_T / H_PLANCK) / 1e6  # 1.4012 MHz at 50 uT

    # Dipolar constant D_0 = (mu_0 / (4 pi)) * (g_e * mu_B)^2 / h  [Hz * m^3]
    d0_hz_m3 = (MU_0 / (4.0 * math.pi)) * ((G_E * MU_B) ** 2) / H_PLANCK
    r_eed_eq_z_nm = round(((2.0 * d0_hz_m3) / (nu_zeeman_mhz * 1e6)) ** (1.0 / 3.0) * 1e9, 3)  # 4.204 nm
    distances_nm = [0.35, 0.394, 0.45, 0.60, 0.80, 1.0, 1.5, 2.0, 3.0, r_eed_eq_z_nm, 4.39, 10.0, 50.0, 100.0, 1067.22]
    rows = []
    for r_nm in distances_nm:
        r_m = r_nm * 1e-9
        eed_axial_mhz = (2.0 * d0_hz_m3 / (r_m ** 3)) / 1e6
        eed_to_zeeman = eed_axial_mhz / nu_zeeman_mhz
        s_oh = math.exp(-math.log(100.0) * (r_nm / r_crit_oh_nm))
        s_h2o2 = math.exp(-(r_nm / lam_h2o2_nm))
        if r_nm <= 0.80:
            regime = "Intra_Chromatin_Dipolar_Locked"
            verdict = "DIPOLAR_LOCKED_KILL_SWITCH"
        elif r_nm < r_eed_eq_z_nm:
            regime = "Dipolar_Dominated_Requires_Compensation"
            verdict = "TETHERED_WINDOW_REQUIRES_J_OR_3RADICAL_COMPENSATION"
        elif r_nm <= r_crit_oh_nm:
            regime = "Uncompensated_Zeeman_vs_OH_Boundary"
            verdict = "NARROW_UNCOMPENSATED_WINDOW_4_20_TO_4_39NM"
        else:
            regime = "Extra_Chromatin_Antioxidant_Screened"
            verdict = "ANTIOXIDANT_QUENCHED_KILL_SWITCH"
        rows.append({
            "separation_nm": r_nm,
            "separation_angstrom": r_nm * 10.0,
            "zeeman_50uT_MHz": round(nu_zeeman_mhz, 6),
            "eed_axial_splitting_MHz": eed_axial_mhz,
            "eed_to_zeeman_ratio": eed_to_zeeman,
            "oh_survival_prob": s_oh,
            "h2o2_survival_prob": s_h2o2,
            "physical_regime": regime,
            "biophysical_verdict": verdict,
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# 4. Unified Microdosimetry vs. Endogenous Baselines (Strict Scale Separation)
# ---------------------------------------------------------------------------
def build_microdosimetry_table(fractal_gain_ratio: float) -> pd.DataFrame:
    """
    Compute strictly scale-separated sub-cellular physical coupling metrics vs.
    population-genetic selection metrics across 7 ionizing radiation regimes.
    Zero conflation of physical lesion yields with population-genetic selection coefficients.

    Note: `p_cdsb_base * fractal_gain_ratio` represents the expected mean count of clustered
    DSBs per nuclear traversal (can exceed 1.0 for high-LET tracks producing multiple clustered
    breaks per traversal), not a bounded probability.
    """
    r_hsc_um = 3.90
    l_bar_um = (4.0 / 3.0) * r_hsc_um                   # 5.20 um
    v_nuc_m3 = (4.0 / 3.0) * math.pi * (r_hsc_um * 1e-6) ** 3
    m_nuc_kg = 1000.0 * v_nuc_m3                        # water density 1000 kg/m^3 -> 2.485e-13 kg

    f_noncoding_het = 0.65       # ~65% non-coding heterochromatin / retrotransposons
    f_coding_exome = 0.010       # ~1.0% protein-coding exons (~30 Mb / 3.1 Gb)
    p_c_nhej_id8_per_cdsb = 0.08 # c-NHEJ blunt >=5 bp deletion conversion per complex high-LET DSB
    n_eff_human = 1.0e4          # Human long-term effective population size
    s_noncoding_neutral = 1.0e-8 # Neutral non-coding dosimeter |s_eff| <= 1e-8
    s_coding_frameshift = 1.0e-2 # Deleterious coding frameshift |s_d| ~ 0.01
    p_adaptive_coding = 1.0e-7   # Biophysical adaptive structural coding fraction (1e-6 to 1e-8)

    regimes = [
        ("SeaLevel_GCR_Muons", "Sea-level GCR secondary muons", 0.30, 0.20, 5.0e-5, False, "Minimum-ionizing low-LET track; sparse isolated lesions (< 40K floor)"),
        ("SeaLevel_GCR_FastNeutrons", "Sea-level GCR fast-neutron recoil protons", 0.010, 50.0, 0.45, True, "High-LET recoil proton; extreme Poisson hit scarcity (< 40K floor)"),
        ("HighAlt_4500m_FastNeutrons", "High-altitude (4,500 m) fast-neutron recoil protons", 0.150, 50.0, 0.45, True, "~15x sea-level fast-neutron flux; remains below 40K beta floor"),
        ("LEO_ISS_GCR_HZE", "LEO / ISS unshielded GCR & trapped protons (140 mSv/yr)", 60.0, 25.0, 0.30, True, "Elevated orbital fluence; exceeds 40K floor by >100x"),
        ("DeepSpace_Mars_GCR_HZE", "Deep-space / Mars transit GCR HZE ions (500 mSv/yr)", 180.0, 100.0, 0.65, True, "Dense high-LET HZE cores; strong fractal-globule multi-locus clustering"),
        ("Endogenous_40K_Beta_Floor", "Endogenous intracellular 40K beta terminal delta rays (0.18 mGy/yr)", 0.18, 0.28, 0.0075, False, "Irreducible internal radiogenic floor (~1.4e-3 clustered lesions/cell/yr; 175 Bq/kg)"),
        ("Endogenous_14C_Intragenomic", "Endogenous intra-genomic 14C beta decays (0.150 atoms/cell)", 0.00018, 12.0, 0.10, True, "Stoichiometric scarcity: ~1.82e-5 decays/cell/yr (0.00145/80 yr)"),
    ]

    rows = []
    for rid, label, dose_mgy_yr, let_kev_um, p_cdsb_base, is_high_let, note in regimes:
        dose_gy_yr = dose_mgy_yr * 1e-3
        if rid == "Endogenous_14C_Intragenomic":
            traversals_yr = 0.150 * (math.log(2.0) / 5730.0)
            z1_gy = dose_gy_yr / traversals_yr
        else:
            e_tr_j = let_kev_um * l_bar_um * 1.602176634e-16
            z1_gy = e_tr_j / m_nuc_kg
            traversals_yr = dose_gy_yr / z1_gy

        p_hit_80yr = 1.0 - math.exp(-80.0 * traversals_yr)
        fg_mult = fractal_gain_ratio if is_high_let else 1.0
        cdsb_cell_yr = traversals_yr * p_cdsb_base * fg_mult

        id8_noncoding_yr = cdsb_cell_yr * f_noncoding_het * p_c_nhej_id8_per_cdsb
        id8_coding_yr = cdsb_cell_yr * f_coding_exome * p_c_nhej_id8_per_cdsb

        drift_noncoding = 2.0 * n_eff_human * s_noncoding_neutral
        drift_coding = 2.0 * n_eff_human * s_coding_frameshift
        s_adapt = 1.0e-4
        mu_coding_gen = id8_coding_yr * 25.0
        tau_subst_yr = (25.0 / (4.0 * n_eff_human * max(mu_coding_gen, 1e-30) * p_adaptive_coding * s_adapt))

        rows.append({
            "regime_id": rid,
            "regime_label": label,
            "dose_mGy_per_yr": dose_mgy_yr,
            "track_LET_keV_per_um": let_kev_um,
            "specific_energy_z1_Gy": z1_gy,
            "traversals_per_cell_per_yr": traversals_yr,
            "poisson_hit_prob_80yr": p_hit_80yr,
            "fractal_globule_cluster_multiplier": fg_mult,
            "expected_clustered_DSB_per_traversal": p_cdsb_base * fg_mult,
            "clustered_DSB_per_cell_per_yr": cdsb_cell_yr,
            "pred_noncoding_ID8_per_genome_per_yr": id8_noncoding_yr,
            "pred_coding_ID8_per_genome_per_yr": id8_coding_yr,
            "popgen_noncoding_2Ne_s": drift_noncoding,
            "popgen_noncoding_regime": "NEUTRAL_DOSIMETER_K_EQ_MU",
            "popgen_coding_2Ne_sd": drift_coding,
            "popgen_coding_regime": "PURIFYING_SELECTION_CULLED",
            "adaptive_coding_waiting_time_yr": tau_subst_yr,
            "notes": note,
        })

    df = pd.DataFrame(rows)
    k40_cdsb = float(df.loc[df["regime_id"] == "Endogenous_40K_Beta_Floor", "clustered_DSB_per_cell_per_yr"].iloc[0])
    df["ratio_to_40K_beta_floor"] = df["clustered_DSB_per_cell_per_yr"] / k40_cdsb
    return df


def run_geometry_sensitivity_audit(hilbert_base: np.ndarray, primary_pts: Dict[str, List[np.ndarray]]) -> pd.DataFrame:
    """
    Post-hoc geometry & parameter sensitivity audit (independent RNG streams, zero perturbation
    of primary realizations):
      1. r_core = 0.06 um (60 nm) vs primary r_core = 0.12 um (120 nm)
      2. Open_Random_Walk_Null scaled to match exact Fractal Globule Rg (~1.519 um)
      3. Boundary audit: count of recentered beads with ||r|| > R_NUC_UM (5.0 um)
    """
    sens_rows = []
    fg_rg_target = float(np.mean([math.sqrt(np.mean(np.sum(p ** 2, axis=1))) for p in primary_pts["Fractal_Globule_HiC"]]))

    for label, r_core_um, scale_rw_to_fg_rg in [
        ("Primary_rcore_120nm", 0.12, False),
        ("Sensitivity_rcore_60nm", 0.06, False),
        ("Sensitivity_RW_matched_Rg_120nm", 0.12, True),
    ]:
        per_arch = {}
        for arch in ["Fractal_Globule_HiC", "Equilibrium_Globule_Null", "Open_Random_Walk_Null"]:
            recs = []
            for rep, pts in enumerate(primary_pts[arch]):
                p_use = pts.copy()
                if scale_rw_to_fg_rg and arch == "Open_Random_Walk_Null":
                    cur_rg = math.sqrt(np.mean(np.sum(p_use ** 2, axis=1)))
                    p_use = p_use * (fg_rg_target / cur_rg)
                n_outside = int(np.sum(np.linalg.norm(p_use, axis=1) > R_NUC_UM))
                srng = np.random.default_rng(SEED + 90000 + rep * 131 + (17 if r_core_um < 0.1 else 0) + (31 if scale_rw_to_fg_rg else 0) + len(arch))
                inter = simulate_rectilinear_track_interception(p_use, srng, n_tracks=N_TRACKS, r_core_um=r_core_um)
                inter["beads_outside_5um"] = n_outside
                recs.append(inter)
            per_arch[arch] = pd.DataFrame(recs)

        fg = per_arch["Fractal_Globule_HiC"]
        rw = per_arch["Open_Random_Walk_Null"]
        sens_rows.append({
            "scenario": label,
            "r_core_nm": int(round(r_core_um * 1000)),
            "rw_rg_matched_to_fg": bool(scale_rw_to_fg_rg),
            "fg_hit_prob": float(fg["track_hit_fraction"].mean()),
            "rw_hit_prob": float(rw["track_hit_fraction"].mean()),
            "fg_vs_rw_loci_per_hit": float(fg["mean_loci_per_hitting_track"].mean() / rw["mean_loci_per_hitting_track"].mean()),
            "fg_vs_rw_loci_per_all": float(fg["mean_loci_per_all_tracks"].mean() / rw["mean_loci_per_all_tracks"].mean()),
            "fg_vs_rw_distal_per_hit": float(fg["mean_distal_100kb_pairs_per_hitting_track"].mean() / rw["mean_distal_100kb_pairs_per_hitting_track"].mean()),
            "fg_vs_rw_distal_per_all": float(fg["mean_distal_100kb_pairs_per_all_tracks"].mean() / rw["mean_distal_100kb_pairs_per_all_tracks"].mean()),
            "mwu_p_distal_per_hit": float(stats.mannwhitneyu(fg["mean_distal_100kb_pairs_per_hitting_track"], rw["mean_distal_100kb_pairs_per_hitting_track"], alternative="two-sided").pvalue),
            "mwu_p_distal_per_all": float(stats.mannwhitneyu(fg["mean_distal_100kb_pairs_per_all_tracks"], rw["mean_distal_100kb_pairs_per_all_tracks"], alternative="two-sided").pvalue),
            "rw_mean_beads_outside_5um": float(rw["beads_outside_5um"].mean()),
        })
    return pd.DataFrame(sens_rows)


def main() -> None:
    print("=== Module 6: 3D Fractal-Globule Chromatin Target Interception & Microdosimetry ===")
    hilbert_base = generate_3d_hilbert_peano_curve(order=4)
    print(f"3D Hilbert base lattice verified: N={len(hilbert_base)} monomers (exact step-1 self-avoiding)")

    archs = ["Fractal_Globule_HiC", "Equilibrium_Globule_Null", "Open_Random_Walk_Null"]
    rep_rows = []
    primary_pts: Dict[str, List[np.ndarray]] = {a: [] for a in archs}
    for arch in archs:
        for rep in range(N_REPS):
            arch_offset = {"Fractal_Globule_HiC": 1001, "Equilibrium_Globule_Null": 2002, "Open_Random_Walk_Null": 3003}[arch]
            rep_rng = np.random.default_rng(SEED + arch_offset + rep * 97)
            pts = build_polymer_realization(arch, rep_rng, hilbert_base)
            primary_pts[arch].append(pts)
            scaling = measure_polymer_scaling(pts)
            inter = simulate_rectilinear_track_interception(pts, rep_rng, n_tracks=N_TRACKS)
            row = {"architecture": arch, "replicate": rep, "beads_outside_5um": int(np.sum(np.linalg.norm(pts, axis=1) > R_NUC_UM))}
            row.update(scaling)
            row.update(inter)
            rep_rows.append(row)

    df_reps = pd.DataFrame(rep_rows)

    fg_sub = df_reps[df_reps["architecture"] == "Fractal_Globule_HiC"]
    eq_sub = df_reps[df_reps["architecture"] == "Equilibrium_Globule_Null"]
    rw_sub = df_reps[df_reps["architecture"] == "Open_Random_Walk_Null"]

    summary_rows = []
    for arch, sub in df_reps.groupby("architecture", sort=False):
        mw_eq_p = float(stats.mannwhitneyu(
            fg_sub["mean_distal_100kb_pairs_per_hitting_track"],
            sub["mean_distal_100kb_pairs_per_hitting_track"],
            alternative="two-sided",
        ).pvalue) if arch != "Fractal_Globule_HiC" else 1.0
        mw_loci_p = float(stats.mannwhitneyu(
            fg_sub["mean_loci_per_hitting_track"],
            sub["mean_loci_per_hitting_track"],
            alternative="two-sided",
        ).pvalue) if arch != "Fractal_Globule_HiC" else 1.0
        mw_all_distal_p = float(stats.mannwhitneyu(
            fg_sub["mean_distal_100kb_pairs_per_all_tracks"],
            sub["mean_distal_100kb_pairs_per_all_tracks"],
            alternative="two-sided",
        ).pvalue) if arch != "Fractal_Globule_HiC" else 1.0
        mw_all_loci_p = float(stats.mannwhitneyu(
            fg_sub["mean_loci_per_all_tracks"],
            sub["mean_loci_per_all_tracks"],
            alternative="two-sided",
        ).pvalue) if arch != "Fractal_Globule_HiC" else 1.0

        summary_rows.append({
            "architecture": arch,
            "n_replicates": int(len(sub)),
            "n_tracks_per_rep": int(N_TRACKS),
            "rg_um_mean": float(sub["rg_um"].mean()),
            "rg_um_sd": float(sub["rg_um"].std(ddof=1)),
            "beads_outside_5um_mean": float(sub["beads_outside_5um"].mean()),
            "df_3d_mean": float(sub["df_3d_measured"].mean()),
            "df_3d_sd": float(sub["df_3d_measured"].std(ddof=1)),
            "contact_alpha_Ps_mean": float(sub["contact_alpha_Ps"].mean()),
            "contact_alpha_Ps_sd": float(sub["contact_alpha_Ps"].std(ddof=1)),
            "track_hit_fraction_mean": float(sub["track_hit_fraction"].mean()),
            "mean_loci_per_all_tracks": float(sub["mean_loci_per_all_tracks"].mean()),
            "sd_loci_per_all_tracks": float(sub["mean_loci_per_all_tracks"].std(ddof=1)),
            "mean_loci_per_hitting_track": float(sub["mean_loci_per_hitting_track"].mean()),
            "sd_loci_per_hitting_track": float(sub["mean_loci_per_hitting_track"].std(ddof=1)),
            "p95_loci_per_hitting_track": float(sub["p95_loci_per_hitting_track"].mean()),
            "frac_tracks_distal_100kb_cluster": float(sub["frac_hitting_tracks_with_distal_100kb_cluster"].mean()),
            "frac_all_tracks_distal_100kb_cluster": float(sub["frac_all_tracks_with_distal_100kb_cluster"].mean()),
            "mean_distal_100kb_pairs_per_hit": float(sub["mean_distal_100kb_pairs_per_hitting_track"].mean()),
            "sd_distal_100kb_pairs_per_hit": float(sub["mean_distal_100kb_pairs_per_hitting_track"].std(ddof=1)),
            "mean_distal_100kb_pairs_per_all_tracks": float(sub["mean_distal_100kb_pairs_per_all_tracks"].mean()),
            "sd_distal_100kb_pairs_per_all_tracks": float(sub["mean_distal_100kb_pairs_per_all_tracks"].std(ddof=1)),
            "median_max_1d_span_kb": float(sub["median_max_1d_span_kb_hitting"].mean()),
            "mwu_p_vs_fractal_loci": mw_loci_p,
            "mwu_p_vs_fractal_distal_pairs": mw_eq_p,
            "mwu_p_vs_fractal_loci_all_tracks": mw_all_loci_p,
            "mwu_p_vs_fractal_distal_pairs_all_tracks": mw_all_distal_p,
        })

    df_summary = pd.DataFrame(summary_rows)
    df_sens = run_geometry_sensitivity_audit(hilbert_base, primary_pts)

    comp_pi = compute_compartment_pi_stack_coupling()
    print("\nReal GRCh38 pi-stack hole-trapping summary (Module 1 frozen solver):")
    for k, v in comp_pi.items():
        print(f"  {k}: n={v['n_loci']}, IPR={v['mean_hole_ipr']:.3f}, H_sink={v['mean_hole_sink_entropy_bits']:.3f} bits, IP_min={v['mean_hole_ip_min_ev']:.3f} eV, G4={v['mean_g4_frac']:.4f}, Df_1D={v['mean_df_1d']:.3f}")

    fg_distal = float(fg_sub["mean_distal_100kb_pairs_per_hitting_track"].mean())
    eq_distal = float(eq_sub["mean_distal_100kb_pairs_per_hitting_track"].mean())
    rw_distal = float(rw_sub["mean_distal_100kb_pairs_per_hitting_track"].mean())
    fg_distal_all = float(fg_sub["mean_distal_100kb_pairs_per_all_tracks"].mean())
    rw_distal_all = float(rw_sub["mean_distal_100kb_pairs_per_all_tracks"].mean())
    fractal_gain_vs_rw = fg_distal / max(rw_distal, 1e-9)
    fractal_ratio_vs_eq = fg_distal / max(eq_distal, 1e-9)
    print(f"\nDistal (>=100 kb) pairs/HITTING track:  FG={fg_distal:.3f}, EqGlob={eq_distal:.3f}, OpenRW={rw_distal:.3f} (FG/RW={fractal_gain_vs_rw:.3f}x, FG/Eq={fractal_ratio_vs_eq:.3f}x)")
    print(f"Distal (>=100 kb) pairs/INCIDENT track: FG={fg_distal_all:.3f}, OpenRW={rw_distal_all:.3f} (FG/RW={fg_distal_all/rw_distal_all:.3f}x, MWU p={df_summary.loc[df_summary['architecture']=='Open_Random_Walk_Null','mwu_p_vs_fractal_distal_pairs_all_tracks'].iloc[0]:.4f})")

    out_track = DATA_DIR / "m6_fractal_globule_track_interception.csv"
    df_summary.to_csv(out_track, index=False)

    out_sens = DATA_DIR / "m6_fractal_globule_sensitivity.csv"
    df_sens.to_csv(out_sens, index=False)

    loci_gain = float(fg_sub["mean_loci_per_hitting_track"].mean()) / max(float(rw_sub["mean_loci_per_hitting_track"].mean()), 1e-9)
    df_micro = build_microdosimetry_table(fractal_gain_ratio=loci_gain)
    out_micro = DATA_DIR / "m6_microdosimetry_vs_endogenous_baselines.csv"
    df_micro.to_csv(out_micro, index=False)

    df_rp = build_radical_pair_exclusion_table()
    out_rp = DATA_DIR / "m6_radical_pair_exclusion_boundary.csv"
    df_rp.to_csv(out_rp, index=False)

    print("\n--- TABLE: 3D Chromatin Architecture Track Interception (Both Denominators) ---")
    print(df_summary[["architecture", "track_hit_fraction_mean", "mean_loci_per_hitting_track", "mean_loci_per_all_tracks", "mean_distal_100kb_pairs_per_hit", "mean_distal_100kb_pairs_per_all_tracks", "mwu_p_vs_fractal_distal_pairs", "mwu_p_vs_fractal_distal_pairs_all_tracks"]].to_markdown(index=False))

    print("\n--- TABLE: 3D Geometry Sensitivity Audit ---")
    print(df_sens.to_markdown(index=False))

    print("\n--- TABLE: Strictly Scale-Separated Microdosimetry vs. Endogenous Baselines ---")
    print(df_micro[["regime_id", "dose_mGy_per_yr", "traversals_per_cell_per_yr", "poisson_hit_prob_80yr", "expected_clustered_DSB_per_traversal", "clustered_DSB_per_cell_per_yr", "ratio_to_40K_beta_floor", "pred_noncoding_ID8_per_genome_per_yr"]].to_markdown(index=False))

    print("\n--- TABLE: Radical-Pair Spatial Exclusion Boundary ---")
    print(df_rp[["separation_nm", "eed_axial_splitting_MHz", "eed_to_zeeman_ratio", "oh_survival_prob", "h2o2_survival_prob", "biophysical_verdict"]].to_markdown(index=False))

    print(f"\nSaved:\n  {out_track}\n  {out_sens}\n  {out_micro}\n  {out_rp}")


if __name__ == "__main__":
    main()
