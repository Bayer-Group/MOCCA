"""
Non-negative least squares solvers using KKT-check clipping method.
"""

import numpy as np


def _as_2d_rhs(b):
    """Ensure b is (m, k) with k >= 1, return b2d and a flag to squeeze outputs back if k==1."""
    b = np.asarray(b)
    if b.ndim == 1:
        return b[:, None], True
    elif b.ndim == 2:
        return b, False
    else:
        raise ValueError("b must be 1D or 2D (m,) or (m,k)")


def ls_solution(A, b, prefer_gram=True):
    """
    Unconstrained least-squares solution X_ls for possibly multiple right-hand sides b.
    Returns:
      X_ls: (n, k), Gram G: (n, n), C: (n, k) where C = A^T b.
    """
    A = np.asarray(A)
    b2d, squeeze = _as_2d_rhs(b)
    m, n = A.shape
    k = b2d.shape[1]

    G = A.T @ A
    C = A.T @ b2d  # (n, k)

    if prefer_gram:
        try:
            # Solve G X = C for X (handles k > 1)
            X_ls = np.linalg.solve(G, C)
        except np.linalg.LinAlgError:
            # Fall back to lstsq (handles multiple RHS)
            X_ls = np.linalg.lstsq(A, b2d, rcond=None)[0]
    else:
        X_ls = np.linalg.lstsq(A, b2d, rcond=None)[0]

    return X_ls, G, C


def clip_nonnegative(X):
    """Elementwise clip to the nonnegative orthant; works for 1D and 2D X."""
    return np.maximum(X, 0.0)


def kkt_check(A, b, X, G=None, C=None, tau_x=None, tau_g=None, scale_aware=False, eta=1e-6):
    """
    Vectorized KKT check for NNLS with possibly multiple RHS.
    Inputs:
      - A: (m, n)
      - b: (m,) or (m, k)
      - X: (n,) or (n, k) candidate
      - G: (n, n), optional
      - C: (n,) or (n, k) with C = A^T b, optional
    Returns a dict with per-column metrics; for k=1, scalars are returned.
    """
    A = np.asarray(A)
    b2d, squeeze_b = _as_2d_rhs(b)
    X = np.asarray(X)
    if X.ndim == 1:
        X2d = X[:, None]
        squeeze_x = True
    elif X.ndim == 2:
        X2d = X
        squeeze_x = False
    else:
        raise ValueError("X must be 1D or 2D (n,) or (n,k)")

    m, n = A.shape
    _, k = b2d.shape

    # Precompute Gram and C if not provided
    if G is None:
        G = A.T @ A
    if C is None:
        C = A.T @ b2d
    elif C.ndim == 1:
        C = C[:, None]

    # Residual and gradient (use Gram for g)
    # r = A X - b ; g = G X - C
    r = A @ X2d - b2d
    g = G @ X2d - C

    # Thresholds (per-column)
    if tau_x is None:
        # tau_x_j = 1e-12 * max(1, ||x_j||_inf)
        tau_x_vec = 1e-12 * np.maximum(1.0, np.max(np.abs(X2d), axis=0))
    else:
        tau_x_arr = np.asarray(tau_x)
        if tau_x_arr.ndim == 0:
            tau_x_vec = np.full(k, float(tau_x_arr))
        elif tau_x_arr.ndim == 1 and tau_x_arr.shape[0] == k:
            tau_x_vec = tau_x_arr
        else:
            raise ValueError("tau_x must be scalar or length-k array")

    if tau_g is None:
        # tau_g_j = 1e-8 * max(1, ||c_j||_inf)
        tau_g_vec = 1e-8 * np.maximum(1.0, np.max(np.abs(C), axis=0))
    else:
        tau_g_arr = np.asarray(tau_g)
        if tau_g_arr.ndim == 0:
            tau_g_vec = np.full(k, float(tau_g_arr))
        elif tau_g_arr.ndim == 1 and tau_g_arr.shape[0] == k:
            tau_g_vec = tau_g_arr
        else:
            raise ValueError("tau_g must be scalar or length-k array")

    # Active and zero sets per column
    P_mask = X2d > tau_x_vec[None, :]  # (n, k)
    Z_mask = ~P_mask

    # Stationarity residual v_P and dual violation v_Z (per column)
    if scale_aware:
        col_norms = np.linalg.norm(A, axis=0)  # (n,)
        r_norms = np.linalg.norm(r, axis=0)  # (k,)
        tau_g_i = eta * col_norms[:, None] * r_norms[None, :]  # (n, k)

        # v_P = max_i>0 max(0, |g_i| - tau_g_i)
        gp = np.where(P_mask, np.maximum(0.0, np.abs(g) - tau_g_i), -np.inf)
        v_P = np.max(gp, axis=0)
        v_P = np.where(np.isneginf(v_P), 0.0, v_P)

        # v_Z = max_i=0 max(0, -g_i - tau_g_i)
        gz = np.where(Z_mask, np.maximum(0.0, -g - tau_g_i), -np.inf)
        v_Z = np.max(gz, axis=0)
        v_Z = np.where(np.isneginf(v_Z), 0.0, v_Z)
    else:
        gp = np.where(P_mask, np.abs(g), -np.inf)
        v_P = np.max(gp, axis=0)
        v_P = np.where(np.isneginf(v_P), 0.0, v_P)

        gz = np.where(Z_mask, -g, -np.inf)
        v_Z = np.max(gz, axis=0)
        v_Z = np.maximum(0.0, np.where(np.isneginf(v_Z), 0.0, v_Z))

    comp_res = np.max(np.abs(X2d * g), axis=0)
    r_norms = np.linalg.norm(r, axis=0)

    is_optimal_vec = (v_P <= tau_g_vec) & (v_Z <= tau_g_vec)

    out = {
        "is_optimal": is_optimal_vec if (not squeeze_b and not squeeze_x) else bool(is_optimal_vec[0]),
        "v_P": v_P if (not squeeze_b and not squeeze_x) else float(v_P[0]),
        "v_Z": v_Z if (not squeeze_b and not squeeze_x) else float(v_Z[0]),
        "tau_x": tau_x_vec if (not squeeze_b and not squeeze_x) else float(tau_x_vec[0]),
        "tau_g": tau_g_vec if (not squeeze_b and not squeeze_x) else float(tau_g_vec[0]),
        "P_mask": P_mask if (not squeeze_b and not squeeze_x) else P_mask[:, 0],
        "Z_mask": Z_mask if (not squeeze_b and not squeeze_x) else Z_mask[:, 0],
        "g": g if (not squeeze_b and not squeeze_x) else g[:, 0],
        "r_norm": r_norms if (not squeeze_b and not squeeze_x) else float(r_norms[0]),
        "comp_res": comp_res if (not squeeze_b and not squeeze_x) else float(comp_res[0]),
    }
    return out


def nnls_clip_check_refine(
    A,
    b,
    max_iters=20,
    tau_x=None,
    tau_g=None,
    prefer_gram=True,
    ridge=1e-12,
    scale_aware=False,
    eta=1e-6,
    verbose=False,
    max_refine=None,
    refine_indices=None,
):
    """
    Batched workflow:
      1) Compute X_ls and clip to X >= 0 for all RHS.
      2) Run a batched KKT check.
      3) If some columns fail, refine only those:
         - Add violating zero indices (g_i < -tau_g_j) to the active set per column.
         - Newton step on the active set: G_PP d = -g_P (per column).
         - Clip negatives and repeat up to max_iters.

    Selection:
      - If refine_indices is provided (list/array of column indices), refine only those columns.
      - Else, refine failing columns; if max_refine is set, refine at most that many columns,
        chosen by largest KKT violation.

    Returns:
      X: (n, k) candidate NNLS solutions
      info: dict with final KKT check and iteration diagnostics
    """
    A = np.asarray(A)
    b2d, squeeze_b = _as_2d_rhs(b)
    m, n = A.shape
    k = b2d.shape[1]

    X_ls, G, C = ls_solution(A, b2d, prefer_gram=prefer_gram)
    X = clip_nonnegative(X_ls)

    history = []

    # Helper to pick which columns to refine
    def select_to_refine(kkt_out):
        is_optimal = np.asarray(kkt_out["is_optimal"])
        fail_mask = ~is_optimal
        fail_idx = np.where(fail_mask)[0]
        if refine_indices is not None:
            sel = np.intersect1d(fail_idx, np.asarray(refine_indices, dtype=int))
        else:
            sel = fail_idx
        if max_refine is not None and sel.size > max_refine:
            # Score columns by violation magnitude: max(v_P - tau_g, v_Z - tau_g)
            vP = np.asarray(kkt_out["v_P"])
            vZ = np.asarray(kkt_out["v_Z"])
            taug = np.asarray(kkt_out["tau_g"])
            score = np.maximum(vP - taug, vZ - taug)
            # Keep top max_refine among sel
            order = np.argsort(-score[sel])
            sel = sel[order[:max_refine]]
        return sel

    for it in range(max_iters + 1):
        kkt = kkt_check(
            A, b2d, X, G=G, C=C, tau_x=tau_x, tau_g=tau_g, scale_aware=scale_aware, eta=eta
        )
        is_optimal = np.asarray(kkt["is_optimal"])
        vP = np.asarray(kkt["v_P"])
        vZ = np.asarray(kkt["v_Z"])
        rnorm = np.asarray(kkt["r_norm"])
        comp = np.asarray(kkt["comp_res"])
        P_mask = np.asarray(kkt["P_mask"])
        g_all = np.asarray(kkt["g"])
        tau_g_vec = (
            np.asarray(kkt["tau_g"])
            if isinstance(kkt["tau_g"], np.ndarray)
            else np.full(k, float(kkt["tau_g"]))
        )

        history.append(
            {
                "iter": it,
                "n_optimal": int(np.count_nonzero(is_optimal)),
                "n_fail": int(k - np.count_nonzero(is_optimal)),
                "max_v_P": float(np.max(vP)),
                "max_v_Z": float(np.max(vZ)),
                "avg_r_norm": float(np.mean(rnorm)),
                "avg_comp": float(np.mean(comp)),
            }
        )
        if verbose:
            print(
                f"[iter {it:02d}] optimal {np.count_nonzero(is_optimal)}/{k} "
                f"max vP={np.max(vP):.3e} max vZ={np.max(vZ):.3e} "
                f"avg r={np.mean(rnorm):.3e}"
            )

        if np.all(is_optimal):
            return X if not squeeze_b else X[:, 0], {"kkt": kkt, "history": history, "X_ls": X_ls}

        # Select columns to refine this iteration
        refine_cols = select_to_refine(kkt)
        if refine_cols.size == 0:
            # Nothing selected to refine, stop
            return X if not squeeze_b else X[:, 0], {"kkt": kkt, "history": history, "X_ls": X_ls}

        # Group columns by active set size. Each small system keeps its own
        # right-hand side, just as in a separate Newton step per column.
        active = P_mask[:, refine_cols] | (g_all[:, refine_cols] < -tau_g_vec[refine_cols])
        sizes = np.count_nonzero(active, axis=0)
        for size in np.unique(sizes):
            selected = sizes == size
            cols = refine_cols[selected]
            if size == 0:
                # Start at the one-dimensional optimum of the most violated index.
                rows = np.argmin(g_all[:, cols], axis=0)
                diag = G[rows, rows]
                values = np.divide(C[rows, cols], diag, where=diag > 0,
                                   out=np.zeros_like(X[rows, cols]))
                X[rows, cols] = np.maximum(values, 0.0)
                continue

            rows = np.nonzero(active[:, selected].T)[1].reshape(-1, size)
            # Limit auxiliary storage for unusually large active sets.
            batch_size = max(1, 1_000_000 // (size * size))
            for start in range(0, len(cols), batch_size):
                batch = slice(start, start + batch_size)
                _newton_step(X, G, g_all, rows[batch], cols[batch], ridge)

    # Max iterations reached
    final_kkt = kkt_check(A, b2d, X, G=G, C=C, tau_x=tau_x, tau_g=tau_g, scale_aware=scale_aware, eta=eta)
    return X if not squeeze_b else X[:, 0], {"kkt": final_kkt, "history": history, "X_ls": X_ls}


def _newton_step(X, G, gradient, rows, cols, ridge):
    """Update a batch of equally sized active sets in place."""
    systems = G[rows[:, :, None], rows[:, None, :]]
    indices = (rows, cols[:, None])
    rhs = -gradient[indices]
    try:
        steps = np.linalg.solve(systems, rhs[..., None])[..., 0]
    except np.linalg.LinAlgError:
        # A singular system must not regularize other columns in its batch.
        for i, (matrix, target) in enumerate(zip(systems, rhs)):
            try:
                step = np.linalg.solve(matrix, target)
            except np.linalg.LinAlgError:
                step = np.linalg.lstsq(
                    matrix + ridge * np.eye(len(target)), target, rcond=None
                )[0]
            idx = (rows[i], cols[i])
            X[idx] = np.maximum(X[idx] + step, 0.0)
    else:
        X[indices] = np.maximum(X[indices] + steps, 0.0)


def clip_and_kkt(A, b, tau_x=None, tau_g=None, prefer_gram=True, scale_aware=False, eta=1e-6):
    """
    Convenience wrapper: clip the LS solution and KKT-check (vectorized across columns of b).
    Returns:
      X_clip: (n, k) if b is (m, k); (n,) if b is (m,)
      kkt: per-column KKT metrics (arrays for k>1; scalars for k=1)
    """
    A = np.asarray(A)
    b2d, squeeze_b = _as_2d_rhs(b)
    X_ls, G, C = ls_solution(A, b2d, prefer_gram=prefer_gram)
    X_clip = clip_nonnegative(X_ls)
    kkt = kkt_check(A, b2d, X_clip, G=G, C=C, tau_x=tau_x, tau_g=tau_g, scale_aware=scale_aware, eta=eta)
    return X_clip if not squeeze_b else X_clip[:, 0], kkt
