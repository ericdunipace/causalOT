sinkhorn_compiled <- local({
  compiled <- NULL
  function() {
    if (is.null(compiled)) {
      compiled <<- torch::jit_compile(
        "
      
def online_cost_block(x: Tensor, y: Tensor, p: float) -> Tensor:
    if p == 2.0:
        C = (x * x).sum(1).view(-1, 1) / 2.0 + (y * y).sum(1).view(1, -1) / 2.0 - x.matmul(y.t())
        return C.clamp_min(0.0)
    if p == 1.0:
        return torch.cdist(x, y, p=1.0)
    return torch.cdist(x, y, p=p).pow(p) / p
      
def ridge(X: Tensor, y: Tensor, scale: float) -> Tensor:
    p = X.size(1)

    I = torch.eye(p, dtype=X.dtype, device=X.device)
    A = X.t().matmul(X) + scale * I
    return torch.linalg_solve(A, X.t().mv(y))

def anderson_step(Tf: Tensor, r: Tensor, F_hist: List[Tensor], R_hist: List[Tensor],
                  m: int, ridge_rel: float) -> Tensor:
    F_hist.append(Tf) # f potentials
    R_hist.append(r) # diff between iteration n and n+1
    if len(R_hist) > m + 1: # remove history 
        F_hist.pop(0)
        R_hist.pop(0)
    n_hist = len(R_hist)
    if n_hist == 1:
        return Tf
    dR = torch.stack([R_hist[j] - R_hist[j - 1] for j in range(1, n_hist)], 1)
    dF = torch.stack([F_hist[j] - F_hist[j - 1] for j in range(1, n_hist)], 1)
    scale = float((dR * dR).sum(dim=0).max())
    if not (scale > 0.0):  # if residuals 0, return original tensor
        return Tf
    gamma = ridge(dR, r, ridge_rel * scale)
    return Tf - dF.matmul(gamma)
      

def softmin(eps: float, C_xy: Tensor, y_potential: Tensor, b_log: Tensor):
            return -eps * (y_potential/eps + b_log - C_xy/eps).logsumexp(1)

def online_softmin(x: Tensor, y: Tensor, G: Tensor, P: float, p: float, rows: int) -> Tensor:
    # out_i = logsumexp_j (G_j - P * C(x_i, y_j))
    # G = potential/epsilon + a_log
    # P = penalty
    xc = x
    yc = y
    # xc, yc = online_center(x, y, p) # only used for p = 2 accuracy; now moved into R
    n = xc.size(0)
    out = torch.empty(n, dtype=x.dtype, device=x.device)
    if p == 2.0: # p = 2 gets extra efficiency
        yt = (yc * P).t().contiguous()
        bias = (G - P * (yc * yc).sum(1) / 2.0).view(1, -1)
        xx = P * (xc * xc).sum(1) / 2.0
        for i in range(0, n, rows):
            E = torch.addmm(bias, xc[i:i + rows], yt)
            out[i:i + rows] = E.logsumexp(1) - xx[i:i + rows]
    else:
        Gv = G.view(1, -1)
        for i in range(0, n, rows):
            out[i:i + rows] = (Gv - P * online_cost_block(xc[i:i + rows], yc, p)).logsumexp(1)
    return  -out / P
   
def dense_kernel_sweep(Kt: Tensor, lu: Tensor, a: Tensor, b: Tensor, s_tiny: float):
    # Kt = exp((f0 + g0 - C) / e);  f = f0 + e*lu,  g = g0 + e*lv
    s = Kt.t().mv(a * lu.exp())     # today's r, without the exp(lv) factor
    lv = -s.log()                    # g is the c-transform of f
    t = Kt.mv(b * lv.exp())          # today's acc, without the exp(lu) factor
    lu_new = -t.log()
    c = b.dot(lv)                    # gauge: keep b.g = 0
    ok = sums_ok(s, s_tiny) and sums_ok(t, s_tiny)
    return lu_new + c, lv - c, ok

def build_kernel(C: Tensor, f0: Tensor, g0: Tensor, e: float) -> Tensor:
    return C.neg().add_(f0.view(-1, 1)).add_(g0.view(1, -1)).div_(e).exp_()
        
def sums_ok(s: Tensor, s_tiny: float) -> bool:
    return float(s.min()) > s_tiny and float(s.max()) < 1.0 / s_tiny

def dense_log_sweep(C: Tensor, f0: Tensor, g0: Tensor, lu: Tensor, e: float, a_log: Tensor, b_log: Tensor, b: Tensor):
    f = f0 + lu * e
    g = softmin(e, C.t(), f, a_log)
    g = g - b.dot(g)
    return (softmin(e, C, g, b_log) - f0) / e, (g - g0) / e

def dense_kernel_self_sweep(Kt: Tensor, lu: Tensor, a: Tensor, s_tiny: float) -> Tuple[Tensor, bool]:
    # Kt = exp((f0_i + f0_j - C_ij) / e);  f = f0 + e*lu
    s = Kt.t().mv(a * lu.exp())
    return 0.5 * (lu - s.log()), sums_ok(s, s_tiny)

def dense_log_self_sweep(C: Tensor, f0: Tensor, lu: Tensor, e: float, a_log: Tensor) -> Tensor:
    f = f0 + lu * e
    return (0.5 * (f + softmin(e, C, f, a_log)) - f0) / e
  
def online_kernel_parts(x: Tensor, y: Tensor, f0: Tensor, g0: Tensor,
                        e: float, p: float) -> Tuple[Tensor, Tensor, Tensor]:
    # Fixed pieces of K_ji = exp((f0_i + g0_j - C(x_i, y_j)) / e). Built once per
    # absorption, so every sweep recomputes the same rounded blocks bit for bit.
    if p == 2.0:
        xt = (x / e).t().contiguous()
        fx = ((f0 - (x * x).sum(1) / 2.0) / e).view(1, -1)
        gy = ((g0 - (y * y).sum(1) / 2.0) / e).view(-1, 1)
    else:
        xt = x
        fx = f0.view(1, -1)
        gy = g0.view(-1, 1)
    return xt, fx, gy

def online_kernel_block(x: Tensor, y: Tensor, xt: Tensor, fx: Tensor, gy: Tensor,
                        j: int, rows: int, e: float, p: float) -> Tensor:
    # rows j:j+rows of y against all of x
    if p == 2.0:
        return torch.addmm(fx, y[j:j + rows], xt).add_(gy[j:j + rows]).exp_()
    return ((gy[j:j + rows] + fx - online_cost_block(y[j:j + rows], x, p)) / e).exp_()

def online_kernel_sweep(x: Tensor, y: Tensor, xt: Tensor, fx: Tensor, gy: Tensor,
                        lu: Tensor, a: Tensor, b: Tensor, e: float, p: float,
                        rows_y: int, s_tiny: float) -> Tuple[Tensor, Tensor, bool]:
    # Same as dense_kernel_sweep, one pass over blocks of y:
    # s_j = sum_i K_ji a_i e^{lu_i} is complete inside block j, so t accumulates in the same pass.
    au = a * lu.exp()
    s = torch.empty(y.size(0), dtype=x.dtype, device=x.device)
    t = torch.zeros(x.size(0), dtype=x.dtype, device=x.device)
    for j in range(0, y.size(0), rows_y):
        K = online_kernel_block(x, y, xt, fx, gy, j, rows_y, e, p)
        sj = K.mv(au)
        s[j:j + rows_y] = sj
        t += K.t().mv(b[j:j + rows_y] / sj)    # b_j e^{lv_j} = b_j / s_j
    lv = -s.log()
    lu_new = -t.log()
    c = b.dot(lv)                              # gauge: keep b.g = 0
    ok = sums_ok(s, s_tiny) and sums_ok(t, s_tiny)
    return lu_new + c, lv - c, ok

def online_log_sweep(x: Tensor, y: Tensor, f0: Tensor, g0: Tensor, lu: Tensor, e: float,
                     a_log: Tensor, b_log: Tensor, b: Tensor, p: float,
                     rows_x: int, rows_y: int) -> Tuple[Tensor, Tensor]:
    f = f0 + lu * e
    g = online_softmin(y, x, f / e + a_log, 1.0 / e, p, rows_y)
    g = g - b.dot(g)
    Tf = online_softmin(x, y, g / e + b_log, 1.0 / e, p, rows_x)
    return (Tf - f0) / e, (g - g0) / e

def online_kernel_self_sweep(x: Tensor, xt: Tensor, fx: Tensor, gx: Tensor, lu: Tensor,
                             a: Tensor, e: float, p: float, rows: int,
                             s_tiny: float) -> Tuple[Tensor, bool]:
    # K_ji = exp((f0_i + f0_j - C_ji) / e), symmetric; s_j = sum_i K_ji a_i e^{lu_i}
    au = a * lu.exp()
    s = torch.empty(x.size(0), dtype=x.dtype, device=x.device)
    for j in range(0, x.size(0), rows):
        K = online_kernel_block(x, x, xt, fx, gx, j, rows, e, p)
        s[j:j + rows] = K.mv(au)
    return 0.5 * (lu - s.log()), sums_ok(s, s_tiny)

def online_log_self_sweep(x: Tensor, f0: Tensor, lu: Tensor, e: float, a_log: Tensor,
                          p: float, rows: int) -> Tensor:
    f = f0 + lu * e
    S = online_softmin(x, x, f / e + a_log, 1.0 / e, p, rows)
    return (0.5 * (f + S) - f0) / e

def kernel_parts(X: Tensor, Y: Tensor, f0: Tensor, g0: Tensor,
                 e: float, p: float, online: bool) -> Tuple[Tensor, Tensor, Tensor]:
    # Dense: X is C, returns (Kt, f0, g0); the last two are unused placeholders.
    # Online: X, Y are the points, returns (xt, fx, gy).
    if online:
        return online_kernel_parts(X, Y, f0, g0, e, p)
    return build_kernel(X, f0, g0, e), f0, g0

def kernel_sweep(X: Tensor, Y: Tensor, K1: Tensor, K2: Tensor, K3: Tensor,
               lu: Tensor, a: Tensor, b: Tensor, e: float, p: float,
               rows_y: int, s_tiny: float, online: bool) -> Tuple[Tensor, Tensor, bool]:
    if online:
        return online_kernel_sweep(X, Y, K1, K2, K3, lu, a, b, e, p, rows_y, s_tiny)
    return dense_kernel_sweep(K1, lu, a, b, s_tiny)

def log_sweep(X: Tensor, Y: Tensor, f0: Tensor, g0: Tensor, lu: Tensor, e: float,
                   a_log: Tensor, b_log: Tensor, b: Tensor, p: float,
                   rows_x: int, rows_y: int, online: bool) -> Tuple[Tensor, Tensor]:
    if online:
        return online_log_sweep(X, Y, f0, g0, lu, e, a_log, b_log, b, p, rows_x, rows_y)
    return dense_log_sweep(X, f0, g0, lu, e, a_log, b_log, b)

def sinkhorn_xy(X: Tensor, Y: Tensor,
                a_log: Tensor, b_log: Tensor, a: Tensor, b: Tensor,
                f_xy: Tensor, g_yx: Tensor,
                eps_path: Tensor, eps: float, tol: float, m: int,
                p: float, rows_x: int, rows_y: int,
                T_abs: float, s_tiny: float, ridge_rel: float,
                online: bool, use_kernel: bool):
    # Dense: X = Y = C_xy. Online: X, Y are the points x, y.
    # use_kernel = False: log-domain sweeps only (the reference path, sinkhorn_ratio = FALSE).
    e_prev = -1.0
    c0 = b.dot(g_yx)
    f0 = f_xy + c0
    g0 = g_yx - c0
    lu = torch.zeros_like(f0)
    lv = torch.zeros_like(g0)
    lu_new = lu
    K1 = X                      # typed placeholders, set at the first absorption
    K2 = f0
    K3 = g0
    iterations = 0
    converged = False
    F_hist: List[Tensor] = []
    R_hist: List[Tensor] = []
    viol_prev = -1.0
    absorb = False
    for k in range(eps_path.numel()):
        e = float(eps_path[k])
        if e != e_prev or absorb or (use_kernel and (float(lu.abs().max()) > T_abs or float(lv.abs().max()) > T_abs)):
            f0 = f0 + lu * e_prev    # fold in with the OLD e; lu = 0 on iteration 1
            g0 = g0 + lv * e_prev
            if use_kernel:
                K1, K2, K3 = kernel_parts(X, Y, f0, g0, e, p, online)
            lu = torch.zeros_like(f0)
            lv = torch.zeros_like(g0)
            F_hist.clear()
            R_hist.clear()
            absorb = False
            e_prev = e
        ok = False
        if use_kernel:
            lu_new, lv, ok = kernel_sweep(X, Y, K1, K2, K3, lu, a, b, e, p, rows_y, s_tiny, online)
        if not ok:
            lu_new, lv = log_sweep(X, Y, f0, g0, lu, e, a_log, b_log, b, p, rows_x, rows_y, online)
            absorb = use_kernel      # not True: log-only mode must keep its Anderson history
        iterations += 1
        r = lu_new - lu
        viol = float(r.abs().max())

        # stopping rule; tol is already max(tol, floor), see sinkhorn_precision() in OT.R
        if e == eps and viol < tol:
            converged = True
            break
        if e != eps or m == 0:
            lu = lu_new
            continue
        if viol_prev >= 0.0 and viol > 2.0 * viol_prev:
            F_hist.clear()
            R_hist.clear()
        viol_prev = viol
        lu = anderson_step(lu_new, r, F_hist, R_hist, m, ridge_rel)
    # return lu_new because if code has taken an anderson accel step, then potential is not strictly correct
    return {'f': f0 + lu_new * e_prev, 'g': g0 + lv * e_prev, 'iterations': torch.tensor(iterations), 'converged': torch.tensor(converged)}

def kernel_self_sweep(X: Tensor, K1: Tensor, K2: Tensor, K3: Tensor, lu: Tensor,
                    a: Tensor, e: float, p: float, rows: int,
                    s_tiny: float, online: bool) -> Tuple[Tensor, bool]:
    if online:
        return online_kernel_self_sweep(X, K1, K2, K3, lu, a, e, p, rows, s_tiny)
    return dense_kernel_self_sweep(K1, lu, a, s_tiny)

def log_self_sweep(X: Tensor, f0: Tensor, lu: Tensor, e: float, a_log: Tensor,
                        p: float, rows: int, online: bool) -> Tensor:
    if online:
        return online_log_self_sweep(X, f0, lu, e, a_log, p, rows)
    return dense_log_self_sweep(X, f0, lu, e, a_log)

def sinkhorn_xx(X: Tensor, a_log: Tensor, a: Tensor, f_xx: Tensor,
                eps_path: Tensor, eps: float, tol: float, m: int,
                p: float, rows: int,
                T_abs: float, s_tiny: float, ridge_rel: float,
                online: bool, use_kernel: bool):
    # Dense: X = C_xx. Online: X is the points x.
    e_prev = -1.0
    f0 = f_xx
    lu = torch.zeros_like(f0)
    lu_new = lu
    K1 = X                      # typed placeholders, set at the first absorption
    K2 = f0
    K3 = f0
    iterations = 0
    converged = False
    F_hist: List[Tensor] = []
    R_hist: List[Tensor] = []
    viol_prev = -1.0
    absorb = False
    for k in range(eps_path.numel()):
        e = float(eps_path[k])
        if e != e_prev or absorb or (use_kernel and float(lu.abs().max()) > T_abs):
            f0 = f0 + lu * e_prev
            if use_kernel:
                K1, K2, K3 = kernel_parts(X, X, f0, f0, e, p, online)
            lu = torch.zeros_like(f0)
            F_hist.clear()
            R_hist.clear()
            absorb = False
            e_prev = e
        ok = False
        if use_kernel:
            lu_new, ok = kernel_self_sweep(X, K1, K2, K3, lu, a, e, p, rows, s_tiny, online)
        if not ok:
            lu_new = log_self_sweep(X, f0, lu, e, a_log, p, rows, online)
            absorb = use_kernel      # not True: log-only mode must keep its Anderson history
        iterations += 1
        r = lu_new - lu
        viol = float(r.abs().max())

        # stopping rule; tol is already max(tol, floor), see sinkhorn_precision() in OT.R
        if e == eps and viol < tol:
            converged = True
            break
        if e != eps or m == 0:
            lu = lu_new
            continue
        if viol_prev >= 0.0 and viol > 2.0 * viol_prev:
            F_hist.clear()
            R_hist.clear()
        viol_prev = viol
        lu = anderson_step(lu_new, r, F_hist, R_hist, m, ridge_rel)
    # return lu_new because if code has taken an anderson accel step, then potential f_xx is not strictly correct
    return {'f': f0 + lu_new * e_prev, 'iterations': torch.tensor(iterations), 'converged': torch.tensor(converged)}
"
      )
    }
    compiled
  }
})
