# -*- coding: utf-8 -*-
"""全链条数值实验：RC 梯形网络 MNA 方程组的混合精度 LU 求解。
生成 ../data/*.csv, ../data/summary.json, ../figures/*.pdf|png
运行：python3 experiments.py
"""
import os, json, time, csv
import numpy as np
import mpmath as mp
from scipy.linalg import lu_factor, lu_solve, eigh, solve
from scipy.integrate import trapezoid

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'data'); FIG = os.path.join(HERE, '..', 'figures')
os.makedirs(DATA, exist_ok=True); os.makedirs(FIG, exist_ok=True)

# ---------------- 模型 ----------------
def build_G(n, R=1.0, rho=1.0):
    """r[i] 连接节点 i 与 i+1（节点 0 为源端固定电位），未知节点 1..n。
    因此 G[j,j] = g[j] + g[j+1] (j<n-1), G[n-1,n-1]=g[n-1],
    非对角 G[j,j+1]=G[j+1,j]=-g[j+1]。"""
    r = R * rho ** np.arange(n)
    g = 1.0 / r
    G = np.zeros((n, n))
    for j in range(n):
        G[j, j] = g[j] + (g[j+1] if j+1 < n else 0.0)
        if j+1 < n:
            G[j, j+1] = -g[j+1]; G[j+1, j] = -g[j+1]
    return G

def thomas_mp(n, R=1.0, rho=1.0, b=None, dps=60):
    """高精度三对角 Thomas 求解（任意精度参考解）。"""
    mp.mp.dps = dps
    g = [mp.mpf(1)/(mp.mpf(R)*mp.mpf(rho)**i) for i in range(n)]
    d = [g[i] + (g[i+1] if i+1 < n else 0) for i in range(n)]
    e = [-g[i+1] for i in range(n-1)]
    rhs = [mp.mpf(0)]*n
    if b is not None:
        for i in range(n): rhs[i] = mp.mpf(float(b[i]))
    # forward
    cp = [mp.mpf(0)]*(n-1); dp = [mp.mpf(0)]*n
    cp[0] = e[0]/d[0]; dp[0] = rhs[0]/d[0]
    for i in range(1, n):
        m = d[i] - (e[i-1] if i-1 >= 0 else 0)*cp[i-1]
        if i < n-1: cp[i] = e[i]/m
        dp[i] = (rhs[i] - (e[i-1]*dp[i-1]))/m
    x = [mp.mpf(0)]*n; x[-1] = dp[-1]
    for i in range(n-2, -1, -1):
        x[i] = dp[i] - cp[i]*x[i+1]
    return np.array([float(v) for v in x])

def fp32_lu_solve(A, b):
    lu = lu_factor(A.astype(np.float32))
    return lu_solve(lu, b.astype(np.float32)).astype(np.float64)

def lu_ir(A, b, dtype=np.float32, tol=1e-12, maxit=60):
    """LU-IR：dtype 精度分解 + fp64 残差与修正。返回 x, 迭代次数, 残差历史, 迭代矩阵谱半径等。"""
    Ad = A.astype(np.float64); bn = np.linalg.norm(b, np.inf)
    An = np.linalg.norm(Ad, np.inf)
    lu = lu_factor(A.astype(dtype))
    lu64 = (lu[0].astype(np.float64), lu[1])
    x = np.zeros_like(b, dtype=np.float64)
    hist = []
    def relres(x):
        return np.linalg.norm(b - Ad @ x, np.inf) / (An*np.linalg.norm(x, np.inf) + bn)
    rn = relres(x); hist.append(rn)
    k = 0; diverged = False
    while rn > tol and k < maxit:
        r = b - Ad @ x
        d = lu_solve(lu64, r)
        x = x + d
        k += 1
        rn = relres(x); hist.append(rn)
        if not np.isfinite(rn) or rn > 1e3:
            diverged = True; break
    # 迭代矩阵性质
    Minv = lu_solve(lu64, np.eye(A.shape[0]))
    T = np.eye(A.shape[0]) - Ad @ Minv
    rho_ir = np.max(np.abs(np.linalg.eigvals(T)))
    norm_ir = np.linalg.norm(T, 2)
    # 增长因子 / 分解误差
    U = np.triu(lu64[0]); L = np.tril(lu64[0], -1) + np.eye(A.shape[0])
    P = np.eye(A.shape[0])[np.argsort(lu64[1])] if False else None
    growth = np.max(np.abs(U))/np.max(np.abs(A))
    return x, k, np.array(hist), rho_ir, norm_ir, growth, diverged

def save_csv(path, header, rows):
    with open(path, 'w', newline='') as f:
        w = csv.writer(f); w.writerow(header); w.writerows(rows)

# ---------------- E1: 特征值与条件数 ----------------
def E1():
    rows = []
    ns = [8, 16, 32, 64, 128, 256]
    for n in ns:
        G = build_G(n)
        lam = np.linalg.eigvalsh(G)
        k_num = lam.max()/lam.min()
        k_th = (np.cos(np.pi/(4*n+2)))**2 / (np.sin(np.pi/(4*n+2)))**2
        rows.append(dict(n=n, lam_min=lam.min(), lam_max=lam.max(), kappa_num=k_num,
                         kappa_theory=k_th, lam_formula_err=abs(lam.min()-(2-2*np.cos(np.pi/(2*n+1))))))
    save_csv(os.path.join(DATA, 'eigen_n.csv'),
             ['n','lam_min','lam_max','kappa_num','kappa_theory','lam_formula_err'],
             [[r['n'], r['lam_min'], r['lam_max'], r['kappa_num'], r['kappa_theory'], r['lam_formula_err']] for r in rows])
    # 幂法与反幂法（n=64）
    n = 64; G = build_G(n); rng = np.random.default_rng(1)
    lam = np.linalg.eigvalsh(G)
    # power
    x = rng.standard_normal(n); x /= np.linalg.norm(x); l_old = 0; it_p = 0
    for it in range(100000):
        y = G @ x; l = x @ y; x = y/np.linalg.norm(y); it_p = it+1
        if abs(l-l_old) <= 1e-12*abs(l): break
        l_old = l
    lam_max_p = l
    # inverse iteration
    x = rng.standard_normal(n); x /= np.linalg.norm(x); l_old = 0; it_i = 0
    for it in range(100000):
        y = solve(G, x); l = x @ y; x = y/np.linalg.norm(y); it_i = it+1
        if abs(l-l_old) <= 1e-12*abs(l): break
        l_old = l
    lam_min_i = 1.0/l
    # 几何电阻条件的 κ
    rows2 = []
    for rho in [1.0,1.02,1.05,1.08,1.10,1.12,1.15,1.18,1.20,1.22,1.25,1.28,1.30]:
        G2 = build_G(n, 1.0, rho)
        l2 = np.linalg.eigvalsh(G2)
        rows2.append([rho, l2.max()/l2.min()])
    save_csv(os.path.join(DATA, 'kappa_rho.csv'), ['rho','kappa'], rows2)
    return dict(power_iters=it_p, inv_iters=it_i, lam_max=lam_max_p, lam_min=lam_min_i,
                lam_max_err=abs(lam_max_p-lam.max()), lam_min_err=abs(lam_min_i-lam.min()),
                eigen_n=rows)

# ---------------- E2: 混合精度 DC 扫描 ----------------
def E2(n=64, tol=1e-12):
    rows = []
    rhos = np.round(np.arange(1.0, 1.451, 0.01), 3)
    for rho in rhos:
        G = build_G(n, 1.0, rho)
        b = np.zeros(n); b[-1] = 1.0
        lam = np.linalg.eigvalsh(G); kappa = lam.max()/lam.min()
        xr = thomas_mp(n, 1.0, rho, b); xref = xr/np.max(np.abs(xr))
        bn = b/np.max(np.abs(xr))
        x64 = solve(G, bn)
        x32 = fp32_lu_solve(G, bn)
        # 仅残差判据 1e-12
        xir0, k0, hist0, rho_ir0, norm_ir0, growth0, div0 = lu_ir(G, bn, tol=tol, maxit=50)
        # κ 感知判据：残差 <= min(1e-12, 1e-6/κ)
        tol_eff = min(tol, 1e-6/kappa)
        xir, kit, hist, rho_ir, norm_ir, growth, div = lu_ir(G, bn, tol=tol_eff, maxit=50)
        e64 = np.max(np.abs(x64-xref)); e32 = np.max(np.abs(x32-xref))
        e0 = np.max(np.abs(xir0-xref)); eir = np.max(np.abs(xir-xref))
        def relres(x):
            return np.linalg.norm(bn-G@x, np.inf)/(np.linalg.norm(G,np.inf)*np.linalg.norm(x,np.inf)+np.linalg.norm(bn,np.inf))
        ok = int((relres(xir) <= tol) and (eir <= 1e-6) and (not div))
        rows.append([rho, kappa, e64, e32, e0, eir, relres(x32), relres(xir0), relres(xir),
                     k0, kit, rho_ir, norm_ir, growth, ok, int(div)])
        print(f'E2 rho={rho:.2f} kappa={kappa:.2e} e32={e32:.2e} e_ir12={e0:.2e} e_ir={eir:.2e} it={k0}/{kit} rho_ir={rho_ir:.2e} ok={ok}')
    save_csv(os.path.join(DATA, 'dc_scan.csv'),
             ['rho','kappa','err_fp64','err_fp32','err_ir_res12','err_ir_kaware','res_fp32','res_ir_res12','res_ir_kaware','iters_res12','iters_kaware','rho_ir','norm_ir','growth','success','diverged'], rows)
    return rows

# ---------------- E3: 残差历史 ----------------
def E3():
    n = 64; out = []
    for rho in [1.05, 1.10, 1.15, 1.18, 1.20, 1.22]:
        G = build_G(n, 1.0, rho); b = np.zeros(n); b[-1] = 1.0
        b = b/np.max(np.abs(thomas_mp(n,1.0,rho,b)))
        x, k, hist, rho_ir, norm_ir, g, div = lu_ir(G, b, tol=1e-12, maxit=40)
        for j, v in enumerate(hist):
            out.append([rho, j, v])
    save_csv(os.path.join(DATA, 'ir_history.csv'), ['rho','k','relres'], out)

# ---------------- E4: 经典迭代法与 CG ----------------
def E4(n=64):
    G = build_G(n); b = np.zeros(n); b[-1] = 1.0
    xref = solve(G, b); nrm_ref = np.max(np.abs(xref))
    lam = np.linalg.eigvalsh(G); kappa = lam.max()/lam.min()
    D = np.diag(np.diag(G)); L = np.tril(G, -1); U = np.triu(G, 1)
    rho_J = np.max(np.abs(np.linalg.eigvals(np.linalg.inv(D) @ (-(L+U)))))
    rho_GS = np.max(np.abs(np.linalg.eigvals(np.linalg.inv(D+L) @ (-U))))
    def run_jacobi(tol=1e-10, maxit=200000):
        x = np.zeros(n)
        for it in range(1, maxit+1):
            x = (b - (L+U) @ x)/np.diag(G)
            if np.linalg.norm(b-G@x, np.inf)/np.linalg.norm(b, np.inf) < tol: return it, x
        return maxit, x
    def run_gs(tol=1e-10, maxit=200000):
        x = np.zeros(n)
        for it in range(1, maxit+1):
            for i in range(n):
                s = b[i]
                if i > 0: s -= G[i, i-1]*x[i-1]
                if i < n-1: s -= G[i, i+1]*x[i+1]
                x[i] = s/G[i, i]
            if np.linalg.norm(b-G@x, np.inf)/np.linalg.norm(b, np.inf) < tol: return it, x
        return maxit, x
    def run_cg(tol=1e-10, maxit=5000):
        x = np.zeros(n); r = b.copy(); p = r.copy(); rs = r@r; bnorm = np.linalg.norm(b)
        for it in range(1, maxit+1):
            Ap = G@p; alpha = rs/(p@Ap); x = x + alpha*p; r = r - alpha*Ap
            if np.linalg.norm(r) < tol*bnorm: return it, x
            rs2 = r@r; p = r + (rs2/rs)*p; rs = rs2
        return maxit, x
    itJ, xJ = run_jacobi(); itG, xG = run_gs(); itC, xC = run_cg()
    rows = [[n, kappa, rho_J, rho_GS, itJ, itG, itC,
             np.max(np.abs(xJ-xref))/nrm_ref, np.max(np.abs(xG-xref))/nrm_ref, np.max(np.abs(xC-xref))/nrm_ref]]
    save_csv(os.path.join(DATA, 'iter_methods.csv'),
             ['n','kappa','rho_jacobi','rho_gs','iters_jacobi','iters_gs','iters_cg','err_jacobi','err_gs','err_cg'], rows)
    return dict(kappa=kappa, rho_J=rho_J, rho_GS=rho_GS, itJ=itJ, itG=itG, itC=itC)

# ---------------- E5: 瞬态 ODE ----------------
def E5(n=48, R=1.0, C=1.0, T=2.0):
    G = build_G(n, R, 1.0); b = np.zeros(n); b[-1] = 1.0
    A = G/C
    w, Q = eigh(A)
    vss = solve(G, b)
    def v_exact(t):
        return vss - Q @ (np.exp(-w*t) * (Q.T @ vss))
    def be(h):
        ns = int(round(T/h)); v = np.zeros(n); Aht = A + np.eye(n)/h
        for k in range(ns):
            v = solve(Aht, v/h + b/C)
        return v
    def tr(h):
        ns = int(round(T/h)); v = np.zeros(n); Aht = 0.5*A + np.eye(n)/h
        for k in range(ns):
            v = solve(Aht, v/h - 0.5*A@v + b/C)
        return v
    def rk4(h):
        ns = int(round(T/h)); v = np.zeros(n)
        f = lambda v: -A@v + b/C
        for k in range(ns):
            k1=f(v); k2=f(v+0.5*h*k1); k3=f(v+0.5*h*k2); k4=f(v+h*k3)
            v = v + h/6*(k1+2*k2+2*k3+k4)
        return v
    vt = v_exact(T); nrm = np.max(np.abs(vt))
    hs = [0.1, 0.05, 0.025, 0.0125, 0.00625]
    rows = []
    for h in hs:
        rows.append([h, np.max(np.abs(be(h)-vt))/nrm, np.max(np.abs(tr(h)-vt))/nrm, np.max(np.abs(rk4(h)-vt))/nrm])
    save_csv(os.path.join(DATA, 'ode_convergence.csv'), ['h','err_be','err_tr','err_rk4'], rows)
    # 拟合阶数
    hs = np.array([r[0] for r in rows])
    fits = {}
    for j, name in enumerate(['be','tr','rk4']):
        y = np.array([r[j+1] for r in rows])
        p = np.polyfit(np.log(hs), np.log(y), 1)
        fits[name] = [p[0], np.exp(p[1])]
    # 数值微分：中央差分与向前差分
    t0 = 0.5
    der_exact = float(-(A@v_exact(t0) - b/C)[-1])
    hd = [0.1, 0.05, 0.025, 0.0125, 0.00625]
    drows = []
    for h in hd:
        fwd = (v_exact(t0+h)[-1]-v_exact(t0)[-1])/h
        cen = (v_exact(t0+h)[-1]-v_exact(t0-h)[-1])/(2*h)
        drows.append([h, abs(fwd-der_exact), abs(cen-der_exact)])
    save_csv(os.path.join(DATA, 'diff_convergence.csv'), ['h','err_forward','err_central'], drows)
    dfits = {}
    hd = np.array([r[0] for r in drows])
    for j, name in enumerate(['forward','central']):
        y = np.array([r[j+1] for r in drows]); p = np.polyfit(np.log(hd), np.log(y), 1)
        dfits[name] = [p[0], np.exp(p[1])]
    # 波形误差（混合精度瞬态）
    h = 0.01; ns = int(round(T/h)); Aht = A + np.eye(n)/h
    vref = np.zeros(n); v32 = np.zeros(n); vir = np.zeros(n)
    expl_hist = []
    lus32 = lu_factor(Aht.astype(np.float32)); lus64 = lu_factor(Aht)
    lu64f = (lus32[0].astype(np.float64), lus32[1])
    for k in range(ns):
        rhs = vref/h + b/C
        vref = solve(Aht, rhs)
        rhs32 = (v32/h + b/C)
        v32 = lu_solve(lus32, rhs32.astype(np.float32)).astype(np.float64)
        # IR 2 steps
        x = vir.copy()
        for _ in range(3):
            r = rhs - Aht @ x; x = x + lu_solve(lu64f, r)
        vir = x
        if k % 10 == 0: expl_hist.append([k*h, np.max(np.abs(v32-vref)), np.max(np.abs(vir-vref))])
    save_csv(os.path.join(DATA, 'transient_mp.csv'), ['t','err_fp32','err_ir'], expl_hist)
    # 数值积分：精确波形上的梯形/Simpson/复合 4 点 Gauss
    Iexact = None
    # 解析积分 v_n(t)
    vn = lambda t: float(v_exact(t)[-1])
    Iref = float(vss[-1]*T - np.sum(Q[-1,:]*(Q.T@vss) * (1-np.exp(-w*T))/w))
    hs = [0.2, 0.1, 0.05, 0.025, 0.0125]
    qrows = []
    gl_x, gl_w = np.polynomial.legendre.leggauss(4)
    for h in hs:
        ts = np.arange(0, T+1e-15, h); vs = np.array([vn(t) for t in ts])
        er_trap = abs(trapezoid(vs, ts)-Iref)
        from scipy.integrate import simpson
        er_simp = abs(simpson(vs, x=ts)-Iref)
        # 复合 Gauss-Legendre (4 点)
        tot = 0.0
        for a in ts[:-1]:
            c = 0.5*(a+a+h); r = 0.5*h
            tot += r*np.sum(gl_w*np.array([vn(c+r*x) for x in gl_x]))
        qrows.append([h, er_trap, er_simp, abs(tot-Iref)])
    save_csv(os.path.join(DATA, 'quadrature.csv'), ['h','err_trap','err_simpson','err_gauss4'], qrows)
    qfits = {}
    hs = np.array([r[0] for r in qrows])
    for j, name in enumerate(['trap','simpson','gauss4']):
        y = np.array([r[j+1] for r in qrows]); p = np.polyfit(np.log(hs), np.log(y), 1)
        qfits[name] = [p[0], np.exp(p[1])]
    return dict(fits=fits, dfits=dfits, qfits=qfits, Iref=Iref, T=T, n=n,
                wave_err_fp32=float(np.max(np.abs(v32-vref))), wave_err_ir=float(np.max(np.abs(vir-vref))),
                vmax=float(nrm))

# ---------------- E6: 计时 ----------------
def E6():
    rows = []
    rng = np.random.default_rng(0)
    for n in [128, 256, 512, 1024]:
        G = build_G(n)
        b = np.zeros(n); b[-1] = 1.0
        # warmup
        lu_factor(G.astype(np.float32)); lu_factor(G)
        t32 = []; t64 = []
        for _ in range(3):
            t0 = time.perf_counter(); lu32 = lu_factor(G.astype(np.float32)); t32.append(time.perf_counter()-t0)
            t0 = time.perf_counter(); lu64 = lu_factor(G); t64.append(time.perf_counter()-t0)
        rows.append([n, min(t32), min(t64), min(t64)/min(t32)])
    save_csv(os.path.join(DATA, 'timing.csv'), ['n','t_fp32','t_fp64','speedup_fp64_over_fp32'], rows)
    return rows

# ---------------- E7: 稠密 SPD 压力测试（IR 适用边界） ----------------
def E7(n=40, seed=3):
    rng = np.random.default_rng(seed)
    A0 = rng.standard_normal((n, n))
    Q, _ = np.linalg.qr(A0)
    b = rng.standard_normal(n); b /= np.linalg.norm(b)
    kappas = np.logspace(2, 14, 13)
    rows = []
    for kappa in kappas:
        lam = np.logspace(0, -np.log10(kappa), n)
        A = (Q * lam) @ Q.T
        bn = np.linalg.norm(b, np.inf)
        # mpmath 参考解
        mp.mp.dps = 80
        Am = mp.matrix(A.tolist()); bm = mp.matrix((b/bn).tolist())
        xm = mp.lu_solve(Am, bm)
        xref = np.array([float(v) for v in xm])
        x64 = solve(A, b/bn)
        xir, kit, hist, rho_ir, norm_ir, growth, div = lu_ir(A, b/bn, tol=min(1e-12, 1e-6/kappa), maxit=40)
        e_ir = np.max(np.abs(xir-xref))/np.max(np.abs(xref))
        res_ir = np.linalg.norm((b/bn)-A@xir, np.inf)/(np.linalg.norm(A,np.inf)*np.linalg.norm(xir,np.inf)+1.0)
        ok = int((res_ir <= 1e-12) and (e_ir <= 1e-6) and (not div))
        rows.append([kappa, kit, res_ir, e_ir, rho_ir, norm_ir, growth, ok, int(div)])
        print(f'E7 kappa={kappa:.0e} it={kit} res={res_ir:.1e} err={e_ir:.1e} rho_ir={rho_ir:.2e} ok={ok}')
    save_csv(os.path.join(DATA, 'dense_boundary.csv'),
             ['kappa','iters','res_ir','err_ir','rho_ir','norm_ir','growth','success','diverged'], rows)
    return rows

if __name__ == '__main__':
    t_all = time.time()
    out = {}
    out['E1'] = E1(); print('E1', out['E1']['power_iters'], out['E1']['inv_iters'], out['E1']['lam_min_err'])
    out['E2'] = E2(); print('E2 done')
    E3(); print('E3 done')
    out['E4'] = E4(); print('E4', out['E4'])
    out['E5'] = E5(); print('E5 fits', out['E5']['fits'], out['E5']['qfits'], out['E5']['wave_err_fp32'], out['E5']['wave_err_ir'])
    out['E6'] = E6(); print('E6', out['E6'])
    out['E7'] = E7(); print('E7 done')
    with open(os.path.join(DATA, 'summary.json'), 'w') as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=float)
    print('total time', time.time()-t_all)
