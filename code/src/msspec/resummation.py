# coding: utf-8
"""Sequence extrapolation and series-renormalisation tools for MsSpec PED.

Operates on unfiltered per-order complex amplitudes written when
``MSSPEC_EDGEDP_ORDER_AMP`` is set in MsSpec's factorised edge-recursion solver,
as well as on real polar/azimuthal cross-section sequences.
"""
from __future__ import annotations

import math
import pathlib
from typing import Dict, List, Optional, Tuple, Union

import numpy as np
from scipy.optimize import minimize


def list_order_groups(path: Union[str, pathlib.Path]) -> List[Tuple[int, int, int]]:
    """Return sorted unique ``(jplan, jemet, je)`` blocks in an ``.oamp`` file."""
    groups = set()
    with open(path, 'r', encoding='ascii') as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith('#'):
                continue
            parts = s.split()
            groups.add((int(parts[0]), int(parts[1]), int(parts[2])))
    return sorted(groups)


def load_order_amplitudes(
    path: Union[str, pathlib.Path],
    group: Optional[Tuple[int, int, int]] = None,
) -> Dict[str, object]:
    """Load per-order complex amplitudes from an ``.oamp`` file.

    Parameters
    ----------
    path : str or Path
        Path to the ASCII order-amplitude file produced when
        ``MSSPEC_EDGEDP_ORDER_AMP`` is enabled.
    group : tuple of (int, int, int), optional
        ``(jplan, jemet, je)`` block to extract when multiple planes, emitters,
        or kinetic energies are stored in one file. Defaults to the single block
        present (raising ``ValueError`` if more than one block exists).

    Returns
    -------
    dict
        Keys ``theta``, ``phi``, ``ekin``, ``prefactor``, ``ndir``,
        ``weights``, ``amps``, ``ndif``, ``li``, ``mc_vals``, ``group``.
        ``amps`` has complex128 shape
        ``(n_ang, n_set, n_pol, n_dir, n_mc, ndif + 1)``.
    """
    header_meta: Dict[str, int] = {}
    records = []
    seen_groups = set()
    with open(path, 'r', encoding='ascii') as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith('#'):
                toks = s[1:].split()
                for idx in range(0, len(toks) - 1, 2):
                    header_meta[toks[idx].upper()] = int(toks[idx + 1])
                continue
            parts = s.split()
            grp = (int(parts[0]), int(parts[1]), int(parts[2]))
            seen_groups.add(grp)
            if group is not None and grp != group:
                continue
            theta = float(parts[3])
            phi = float(parts[4])
            ekin = float(parts[5])
            pref = float(parts[6])
            ndir = int(parts[7])
            w = float(parts[8])
            jeps = int(parts[9])
            jdir = int(parts[10])
            mc = int(parts[11])
            floats = np.fromiter((float(x) for x in parts[12:]), dtype=np.float64)
            cvals = floats[0::2] + 1j * floats[1::2]
            records.append((grp, theta, phi, ekin, pref, ndir, w, jeps, jdir, mc, cvals))

    if not records:
        raise ValueError(f'No amplitude records matched in {path} (group={group})')
    if group is None and len(seen_groups) > 1:
        raise ValueError(
            f'Multiple (jplan, jemet, je) groups in {path}: {sorted(seen_groups)}; '
            'pass group=(jplan, jemet, je)'
        )

    ndif = len(records[0][10]) - 1
    li = header_meta.get('LI', (len({r[9] for r in records}) - 1) // 2)
    mc_vals = sorted({r[9] for r in records})
    pol_vals = sorted({r[7] for r in records})
    dir_vals = sorted({r[8] for r in records})
    mc_map = {v: i for i, v in enumerate(mc_vals)}
    pol_map = {v: i for i, v in enumerate(pol_vals)}
    dir_map = {v: i for i, v in enumerate(dir_vals)}

    ang_keys: List[Tuple[float, float]] = []
    ang_map: Dict[Tuple[float, float], int] = {}
    for rec in records:
        akey = (rec[1], rec[2])
        if akey not in ang_map:
            ang_map[akey] = len(ang_keys)
            ang_keys.append(akey)

    n_inner = len(pol_vals) * len(dir_vals) * len(mc_vals)
    per_ang_recs: List[List[tuple]] = [[] for _ in ang_keys]
    for rec in records:
        per_ang_recs[ang_map[(rec[1], rec[2])]].append(rec)

    n_set = len(per_ang_recs[0]) // n_inner
    n_ang = len(ang_keys)
    theta_arr = np.array([k[0] for k in ang_keys], dtype=np.float64)
    phi_arr = np.array([k[1] for k in ang_keys], dtype=np.float64)
    weights = np.zeros((n_ang, n_set), dtype=np.float64)
    amps = np.zeros((n_ang, n_set, len(pol_vals), len(dir_vals), len(mc_vals), ndif + 1), dtype=np.complex128)

    ekin0 = records[0][3]
    pref0 = records[0][4]
    ndir0 = records[0][5]
    for ia, rlist in enumerate(per_ang_recs):
        if len(rlist) != n_set * n_inner:
            raise ValueError(f'Inconsistent inner count at angle index {ia}: {len(rlist)} vs {n_set * n_inner}')
        for idx, rec in enumerate(rlist):
            iset = idx // n_inner
            weights[ia, iset] = rec[6]
            amps[ia, iset, pol_map[rec[7]], dir_map[rec[8]], mc_map[rec[9]], :] = rec[10]

    return {
        'theta': theta_arr,
        'phi': phi_arr,
        'ekin': ekin0,
        'prefactor': pref0,
        'ndir': ndir0,
        'weights': weights,
        'amps': amps,
        'ndif': ndif,
        'li': li,
        'mc_vals': np.array(mc_vals, dtype=int),
        'group': group if group is not None else sorted(seen_groups)[0],
    }


def amplitudes_to_cross_section(
    f_resum: np.ndarray,
    prefactor: float = 1.0,
    ndir: int = 1,
    weights: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Square complex detector amplitudes incoherently into a cross section."""
    sq = np.sum(np.abs(f_resum) ** 2, axis=(-1, -2, -3))
    if weights is not None:
        return np.sum(sq * weights, axis=-1) * (prefactor / float(ndir))
    return np.sum(sq, axis=-1) * (prefactor / float(ndir))


def bare_cross_section(data: Dict[str, object], order: int) -> np.ndarray:
    """Return unrenormalised bare SE cross section truncated at ``order``."""
    amps = data['amps']
    if order < 0 or order > int(data['ndif']):
        raise ValueError(f'Requested order={order} outside [0, {data["ndif"]}]')
    f_sum = np.sum(amps[..., : order + 1], axis=-1)
    return amplitudes_to_cross_section(
        f_sum,
        prefactor=float(data['prefactor']),
        ndir=int(data['ndir']),
        weights=data['weights'],
    )


def match_prefactor_to_reference(data: Dict[str, object], bare_ref_cs: np.ndarray) -> float:
    """Calibrate exact constant ``VKR * CFM`` prefactor from MsSpec ``phd`` output."""
    raw = bare_cross_section(data, int(data['ndif']))
    ratio = float(np.sum(bare_ref_cs * raw) / np.sum(raw * raw))
    data['prefactor'] = float(data['prefactor']) * ratio
    return float(data['prefactor'])


def wynn_epsilon(partial_sums: np.ndarray, tol: float = 1e-13) -> Tuple[np.ndarray, int]:
    """Evaluate Wynn's scalar epsilon table on a sequence ``S_0, ..., S_N``.

    Returns ``eps`` with shape ``(N + 1, N + 1)`` where column ``2*M`` at row
    ``j`` holds ``[L/M](1)`` with ``L = j + M`` (using ``S_0..S_{L+M}``).
    """
    S = np.asarray(partial_sums, dtype=np.complex128)
    n = S.shape[0]
    eps = np.zeros((n, n), dtype=np.complex128)
    eps[:, 0] = S
    prev = np.zeros(n + 1, dtype=np.complex128)
    for k in range(1, n):
        cur_len = n - k
        nxt = np.zeros(cur_len, dtype=np.complex128)
        for j in range(cur_len):
            diff = eps[j + 1, k - 1] - eps[j, k - 1]
            scale = max(1.0, float(abs(eps[j + 1, k - 1]) + abs(eps[j, k - 1])))
            if abs(diff) <= tol * scale:
                nxt[j] = eps[j + 1, k - 1]
            else:
                nxt[j] = prev[j + 1] + 1.0 / diff
        eps[:cur_len, k] = nxt
        prev = eps[:, k - 1]
    return eps, n - 1


def _eval_pade_poly(c: np.ndarray, a: np.ndarray, b: np.ndarray, z: complex) -> complex:
    p_val = np.sum(a * (z ** np.arange(len(a))))
    q_val = np.sum(b * (z ** np.arange(len(b))))
    return p_val / q_val


def pade_svd(
    coeffs: np.ndarray,
    L: int,
    M: int,
    tol: float = 1e-6,
    z: complex = 1.0 + 0.0j,
    pole_guard: float = 1e-7,
) -> Tuple[complex, Tuple[int, int]]:
    """Gonnet--Guettel--Trefethen SVD-regularised Pade approximant ``[L/M](z)``.

    Automatically deflates Froissart doublets via numerical rank thresholding
    relative to ``tol * ||c||_2`` and steps down if an isolated evaluation pole
    falls within ``pole_guard`` of ``z``.
    """
    c = np.asarray(coeffs, dtype=np.complex128)[: L + M + 1]
    if c.shape[0] < L + M + 1:
        raise ValueError(f'Need {L + M + 1} coefficients for [{L}/{M}], got {c.shape[0]}')
    c_norm = float(np.linalg.norm(c))
    if c_norm == 0.0:
        return 0.0 + 0.0j, (0, 0)

    c_scaled = c / c_norm
    m_cur = int(M)
    l_cur = int(L)

    while m_cur > 0:
        rows = np.arange(l_cur + 1, l_cur + m_cur + 1)
        cols = np.arange(0, m_cur + 1)
        idx = rows[:, None] - cols[None, :]
        C = np.where(idx >= 0, c_scaled[np.maximum(idx, 0)], 0.0 + 0.0j)
        _, sv, vh = np.linalg.svd(C, full_matrices=True)
        rank = int(np.sum(sv > tol))
        if rank < m_cur:
            m_cur = rank
            continue

        b = vh[-1, :].conj()
        # Trim spurious near-zero leading denominator entries (poles at 0)
        nz_lead = 0
        while nz_lead < len(b) - 1 and abs(b[nz_lead]) <= tol:
            nz_lead += 1
        if nz_lead > 0:
            m_cur = len(b) - 1 - nz_lead
            continue

        b_norm = float(np.linalg.norm(b))
        q_val = complex(np.sum(b * (z ** np.arange(len(b)))))
        if b_norm == 0.0 or abs(q_val) < pole_guard * b_norm:
            m_cur -= 1
            l_cur = max(0, l_cur - 1)
            continue

        a = np.convolve(c_scaled[: l_cur + 1], b)[: l_cur + 1]
        p_val = complex(np.sum(a * (z ** np.arange(len(a)))))
        return (c_norm * p_val / q_val), (l_cur, m_cur)

    p0 = complex(np.sum(c[: l_cur + 1] * (z ** np.arange(l_cur + 1))))
    return p0, (l_cur, 0)


def vector_pade_svd(
    coeffs_matrix: np.ndarray,
    L: int,
    M: int,
    tol: float = 1e-5,
    z: complex = 1.0 + 0.0j,
    pole_guard: float = 1e-4,
) -> Tuple[np.ndarray, Tuple[int, int], np.ndarray]:
    """Simultaneous shared-denominator Vector SVD-Pade ``[L/M](z)`` across channels.

    Exploits the common scattering resolvent ``(I - zK)^{-1}`` shared across all
    detector directions, polarisations, and core magnetic sublevels to suppress
    single-channel Froissart doublets and estimate dominant eigenvalues of ``K``.
    """
    V = np.asarray(coeffs_matrix, dtype=np.complex128)
    if V.ndim != 2:
        raise ValueError(f'Expected 2D array (n_channels, >= L+M+1), got shape {V.shape}')
    n_need = L + M + 1
    if V.shape[1] < n_need:
        raise ValueError(f'Need {n_need} coefficients for [{L}/{M}], got {V.shape[1]}')
    V = V[:, :n_need]
    v_norm = float(np.linalg.norm(V))
    if v_norm == 0.0:
        return np.zeros(V.shape[0], dtype=np.complex128), (0, 0), np.array([], dtype=np.complex128)

    Vs = V / v_norm
    m_cur = int(M)
    l_cur = int(L)

    while m_cur > 0:
        rows = np.arange(l_cur + 1, l_cur + m_cur + 1)
        cols = np.arange(0, m_cur + 1)
        idx = rows[:, None] - cols[None, :]
        blocks = np.where(idx[None, :, :] >= 0, Vs[:, np.maximum(idx, 0)], 0.0 + 0.0j)
        T = blocks.reshape(-1, m_cur + 1)
        _, sv, vh = np.linalg.svd(T, full_matrices=False)
        if sv.size == 0 or sv[0] == 0.0:
            m_cur = 0
            break
        rank = int(np.sum(sv > tol * sv[0]))
        if rank < m_cur:
            m_cur = rank
            continue

        b = vh[-1, :].conj()
        b_norm = float(np.linalg.norm(b))
        if b_norm == 0.0:
            m_cur = 0
            break
        nz_lead = 0
        while nz_lead < len(b) - 1 and abs(b[nz_lead]) <= tol * b_norm:
            nz_lead += 1
        if nz_lead > 0:
            m_cur = len(b) - 1 - nz_lead
            continue

        q_val = complex(np.sum(b * (z ** np.arange(len(b)))))
        if abs(q_val) < pole_guard * b_norm:
            m_cur -= 1
            l_cur = max(0, l_cur - 1)
            continue

        P = np.zeros(V.shape[0], dtype=np.complex128)
        for n in range(l_cur + 1):
            s = np.zeros(V.shape[0], dtype=np.complex128)
            for j in range(min(n, m_cur) + 1):
                s += b[j] * V[:, n - j]
            P += s * (z ** n)

        lam_est = np.roots(b)
        if lam_est.size:
            lam_est = lam_est[np.argsort(np.abs(lam_est))[::-1]]
        return P / q_val, (l_cur, m_cur), lam_est.astype(np.complex128)

    p0 = np.sum(V[:, : l_cur + 1] * (z ** np.arange(l_cur + 1))[None, :], axis=1)
    return p0, (l_cur, 0), np.array([], dtype=np.complex128)


def resum_amplitudes_vector_pade(
    data: Dict[str, object],
    L: int,
    M: int,
    tol: float = 1e-5,
    pole_guard: float = 1e-4,
    return_poles: bool = False,
) -> Union[np.ndarray, Tuple[np.ndarray, Tuple[int, int], np.ndarray]]:
    """Extrapolate all complex amplitude channels jointly using Vector SVD-Pade."""
    amps = np.asarray(data['amps'], dtype=np.complex128)
    n_need = L + M + 1
    if amps.shape[-1] < n_need:
        raise ValueError(f'Need order >= {L + M}, have {amps.shape[-1] - 1}')
    flat = amps[..., :n_need].reshape(-1, n_need)
    out, deg, lam_est = vector_pade_svd(flat, L, M, tol=tol, pole_guard=pole_guard)
    f_resum = out.reshape(amps.shape[:-1])
    cs = amplitudes_to_cross_section(
        f_resum,
        prefactor=float(data['prefactor']),
        ndir=int(data['ndir']),
        weights=data['weights'],
    )
    if return_poles:
        return cs, deg, lam_est
    return cs


def resum_amplitudes_pade(
    data: Dict[str, object],
    L: int,
    M: int,
    tol: float = 1e-6,
    pole_guard: float = 1e-7,
) -> np.ndarray:
    """Extrapolate each complex partial amplitude channel ``[L/M](1)`` before squaring."""
    amps = np.asarray(data['amps'], dtype=np.complex128)
    n_need = L + M + 1
    if amps.shape[-1] < n_need:
        raise ValueError(f'Need order >= {L + M}, have {amps.shape[-1] - 1}')
    flat = amps[..., :n_need].reshape(-1, n_need)
    out = np.empty(flat.shape[0], dtype=np.complex128)
    for idx in range(flat.shape[0]):
        val, _ = pade_svd(flat[idx], L, M, tol=tol, pole_guard=pole_guard)
        out[idx] = val
    f_resum = out.reshape(amps.shape[:-1])
    return amplitudes_to_cross_section(
        f_resum,
        prefactor=float(data['prefactor']),
        ndir=int(data['ndir']),
        weights=data['weights'],
    )


def resum_amplitudes_wynn(
    data: Dict[str, object],
    L: int,
    M: int,
    tol: float = 1e-13,
) -> np.ndarray:
    """Apply Wynn's epsilon algorithm ``eps_{2M}^{(L-M)}`` to complex amplitudes before squaring."""
    if L < M:
        raise ValueError(f'Wynn epsilon requires L >= M (got L={L}, M={M})')
    amps = np.asarray(data['amps'], dtype=np.complex128)
    n_need = L + M + 1
    if amps.shape[-1] < n_need:
        raise ValueError(f'Need order >= {L + M}, have {amps.shape[-1] - 1}')
    psums = np.cumsum(amps[..., :n_need], axis=-1)
    flat = psums.reshape(-1, n_need)
    out = np.empty(flat.shape[0], dtype=np.complex128)
    j = L - M
    for idx in range(flat.shape[0]):
        eps, _ = wynn_epsilon(flat[idx], tol=tol)
        val = eps[j, 2 * M]
        if not np.isfinite(val):
            val = flat[idx, -1]
        out[idx] = val
    f_resum = out.reshape(amps.shape[:-1])
    return amplitudes_to_cross_section(
        f_resum,
        prefactor=float(data['prefactor']),
        ndir=int(data['ndir']),
        weights=data['weights'],
    )


def resum_intensity_pade(
    sigma_seq: np.ndarray,
    L: int,
    M: int,
    tol: float = 1e-6,
    pole_guard: float = 1e-7,
) -> np.ndarray:
    """Apply SVD-Pade directly to a real cross-section sequence ``sigma_0..sigma_{L+M}``."""
    seq = np.asarray(sigma_seq, dtype=np.float64)
    n_need = L + M + 1
    if seq.shape[0] < n_need:
        raise ValueError(f'Need {n_need} orders, got {seq.shape[0]}')
    coeffs = np.empty_like(seq[:n_need])
    coeffs[0] = seq[0]
    coeffs[1:] = seq[1:n_need] - seq[: n_need - 1]
    flat_c = coeffs.reshape(n_need, -1)
    out = np.empty(flat_c.shape[1], dtype=np.float64)
    for idx in range(flat_c.shape[1]):
        val, _ = pade_svd(flat_c[:, idx], L, M, tol=tol, pole_guard=pole_guard)
        out[idx] = float(np.real(val))
    return out.reshape(seq.shape[1:])


def resum_intensity_wynn(
    sigma_seq: np.ndarray,
    L: int,
    M: int,
    tol: float = 1e-13,
) -> np.ndarray:
    """Apply Wynn's epsilon directly to a real cross-section sequence ``sigma_0..sigma_{L+M}``."""
    if L < M:
        raise ValueError(f'Wynn epsilon requires L >= M (got L={L}, M={M})')
    seq = np.asarray(sigma_seq, dtype=np.float64)
    n_need = L + M + 1
    if seq.shape[0] < n_need:
        raise ValueError(f'Need {n_need} orders, got {seq.shape[0]}')
    flat = seq[:n_need].reshape(n_need, -1)
    out = np.empty(flat.shape[1], dtype=np.float64)
    j = L - M
    for idx in range(flat.shape[1]):
        eps, _ = wynn_epsilon(flat[:, idx].astype(np.complex128), tol=tol)
        val = eps[j, 2 * M]
        out[idx] = float(np.real(val)) if np.isfinite(val) else float(flat[-1, idx])
    return out.reshape(seq.shape[1:])


def renorm_g1_coeffs(Ns: int, omega: complex) -> np.ndarray:
    """Takatsu (2022) Eq. (34) linear coefficients ``R_k(omega, Ns)`` for ``G_1``."""
    om = complex(omega)
    out = np.zeros(Ns + 1, dtype=np.complex128)
    for k in range(Ns + 1):
        s = sum(math.comb(m, k) * ((1.0 - om) ** (m - k)) for m in range(k, Ns + 1))
        out[k] = (om ** (k + 1)) * s
    return out


def renorm_sigma1_coeffs(Ns: int, omega: complex) -> np.ndarray:
    """Takatsu (2022) Eqs. (23), (34) coefficients ``R_k(omega, Ns)`` for ``Sigma_1``."""
    s1 = (1.0 + complex(omega)) / 2.0
    return renorm_g1_coeffs(Ns, s1)


def renorm_pi1_coeffs(Ns: int, omega: complex) -> np.ndarray:
    """Takatsu (2022) Eqs. (35)--(37) coefficients ``R_k(omega, Ns)`` for ``Pi_1``."""
    om = complex(omega)
    n_max = 2 * Ns + 1
    out = np.zeros(n_max + 1, dtype=np.complex128)
    for k in range(n_max + 1):
        s = 0.0j
        for m in range(k // 2, min(k, Ns) + 1):
            if 2 * m >= k and 0 <= k - m <= m:
                s += math.comb(m, k - m) * (om ** (k - m)) * ((1.0 - om) ** (2 * m - k))
            if k - m - 1 >= 0 and k - m - 1 <= m and 2 * m + 1 >= k:
                s += math.comb(m, k - m - 1) * (om ** (k - m)) * ((1.0 - om) ** (2 * m - k + 1))
        out[k] = s
    return out


def resum_amplitudes_renorm(
    data: Dict[str, object],
    mode: str,
    Ns: int,
    omega: complex,
) -> np.ndarray:
    """Evaluate Takatsu (2022) linear renormalised sum on bare order amplitudes."""
    key = mode.strip().lower()
    if key in ('g_1', 'g1', 'g_n'):
        coeffs = renorm_g1_coeffs(Ns, omega)
    elif key in ('sigma_1', 'sigma1', 'sigma_n', 'r_1', 'r1'):
        coeffs = renorm_sigma1_coeffs(Ns, omega)
    elif key in ('pi_1', 'pi1', 'p_1', 'p1'):
        coeffs = renorm_pi1_coeffs(Ns, omega)
    else:
        raise ValueError(f'Unknown renormalisation mode: {mode}')

    amps = np.asarray(data['amps'], dtype=np.complex128)
    n_need = len(coeffs)
    if amps.shape[-1] < n_need:
        raise ValueError(
            f'Mode {mode} at Ns={Ns} needs bare orders up to {n_need - 1}, '
            f'file only has ndif={amps.shape[-1] - 1}'
        )
    f_sum = np.tensordot(amps[..., :n_need], coeffs, axes=([-1], [0]))
    return amplitudes_to_cross_section(
        f_sum,
        prefactor=float(data['prefactor']),
        ndir=int(data['ndir']),
        weights=data['weights'],
    )


def optimize_omega_from_eigs(
    eigs: np.ndarray,
    mode: str = 'G_1',
    starts: Optional[List[Tuple[float, float]]] = None,
) -> Tuple[complex, float]:
    """Minimise renormalised spectral radius over known eigenvalues ``lambda_i``."""
    lam = np.asarray(eigs, dtype=np.complex128).ravel()
    key = mode.strip().lower()
    if key in ('g_1', 'g1', 'g_n'):
        def obj(xy):
            om = xy[0] + 1j * xy[1]
            return float(np.max(np.abs((1.0 - om) + om * lam)))
    elif key in ('sigma_1', 'sigma1', 'sigma_n', 'r_1', 'r1'):
        def obj(xy):
            s1 = 0.5 * (1.0 + (xy[0] + 1j * xy[1]))
            return float(np.max(np.abs((1.0 - s1) + s1 * lam)))
    elif key in ('pi_1', 'pi1', 'p_1', 'p1'):
        def obj(xy):
            om = xy[0] + 1j * xy[1]
            return float(np.max(np.abs((1.0 - om) * lam + om * (lam ** 2))))
    else:
        raise ValueError(f'Unknown renormalisation mode: {mode}')

    if starts is None:
        starts = [(0.75, 0.15), (0.65, -0.15), (0.55, 0.25), (0.55, -0.25), (0.85, 0.0), (0.5, 0.0)]
    best_om = 1.0 + 0.0j
    best_rho = float('inf')
    for x0 in starts:
        res = minimize(obj, np.array(x0, dtype=float), method='Nelder-Mead',
                       options={'xatol': 1e-8, 'fatol': 1e-8, 'maxiter': 2000})
        if float(res.fun) < best_rho:
            best_rho = float(res.fun)
            best_om = float(res.x[0]) + 1j * float(res.x[1])
    return best_om, best_rho
