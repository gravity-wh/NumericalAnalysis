# -*- coding: utf-8 -*-
import os, csv, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import matplotlib.font_manager as fm
from matplotlib.ticker import LogLocator

for p in ['/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc',
          '/usr/share/fonts/opentype/noto/NotoSerifCJK-Regular.ttc']:
    fm.fontManager.addfont(p)
plt.rcParams['font.sans-serif'] = ['Noto Sans CJK SC']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.size'] = 9.5
plt.rcParams['axes.linewidth'] = 0.8
plt.rcParams['lines.markersize'] = 4
plt.rcParams['figure.dpi'] = 150
plt.rcParams['savefig.bbox'] = 'tight'

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'data'); FIG = os.path.join(HERE, '..', 'figures')
os.makedirs(FIG, exist_ok=True)

def load(name):
    with open(os.path.join(DATA, name)) as f:
        r = list(csv.DictReader(f))
    return r

def save(fig, name):
    fig.savefig(os.path.join(FIG, name + '.pdf'))
    fig.savefig(os.path.join(FIG, name + '.png'), dpi=200)
    plt.close(fig)
    print('saved', name)

C = {'blue':'#2b6cb0','red':'#c53030','green':'#2f855a','orange':'#c05621',
     'purple':'#6b46c1','gray':'#4a5568'}

# ---- fig1: kappa vs n & spectrum
rows = load('eigen_n.csv')
n = np.array([float(r['n']) for r in rows]); kn = np.array([float(r['kappa_num']) for r in rows])
kt = np.array([float(r['kappa_theory']) for r in rows])
fig, ax = plt.subplots(1,2, figsize=(7.0,2.6))
ax[0].loglog(n, kn, 'o-', color=C['blue'], label='数值 $\kappa_2$')
ax[0].loglog(n, kt, '--', color=C['red'], label=r'解析 $\cot^2\frac{\pi}{4n+2}$')
p = np.polyfit(np.log(n[2:]), np.log(kn[2:]), 1)
ax[0].loglog(n, np.exp(p[1])*n**p[0], ':', color=C['gray'], label=f'拟合斜率 {p[0]:.2f}')
ax[0].set_xlabel('节点数 $n$'); ax[0].set_ylabel('条件数 $\kappa_2(G)$'); ax[0].legend(fontsize=7, frameon=False)
ax[0].set_title('(a) 条件数随规模增长')
G = np.zeros((64,64))
for j in range(64):
    G[j,j] = 2.0 if j<63 else 1.0
    if j<63: G[j,j+1]=G[j+1,j]=-1.0
lam = np.linalg.eigvalsh(G)[::-1]
ax[1].semilogy(np.arange(1,65), lam, 'o-', ms=2, color=C['green'])
ax[1].set_xlabel('模态序号 $k$'); ax[1].set_ylabel(r'特征值 $\lambda_k$')
ax[1].set_title('(b) $n=64$ 时 $G$ 的谱')
fig.tight_layout(); save(fig,'fig1_kappa')

# ---- fig2: DC error & residual history
rows = load('dc_scan.csv')
k = np.array([float(r['kappa']) for r in rows])
e64 = np.array([float(r['err_fp64']) for r in rows]); e32 = np.array([float(r['err_fp32']) for r in rows])
e0 = np.array([float(r['err_ir_res12']) for r in rows]); ek = np.array([float(r['err_ir_kaware']) for r in rows])
fig, ax = plt.subplots(1,2, figsize=(7.0,3.0))
ax[0].loglog(k,e64,'.',color=C['gray'],label='FP64 LU')
ax[0].loglog(k,e32,'o',ms=3,color=C['red'],label='纯 FP32 LU')
ax[0].loglog(k,e0,'s',ms=2.5,color=C['orange'],label='IR（残差容限 $10^{-12}$）')
ax[0].loglog(k,ek,'^',ms=3,color=C['blue'],label='IR（$\\kappa$ 感知容限）')
ax[0].axhline(1e-6, color='k', ls=':', lw=0.8); ax[0].text(2e9,1.4e-6,'判据 $10^{-6}$',fontsize=7)
ax[0].set_xlabel(r'条件数 $\kappa_2$'); ax[0].set_ylabel(r'前向误差 $\|x-\hat x\|_\infty$')
ax[0].set_title('(a) 误差随条件数'); ax[0].legend(fontsize=6.2, frameon=False, loc='upper center', bbox_to_anchor=(0.5,-0.34), ncol=2, columnspacing=1.0)
hist = load('ir_history.csv')
by = {}
for r in hist: by.setdefault(float(r['rho']), []).append((int(r['k']), float(r['relres'])))
for i,(rho, pts) in enumerate(sorted(by.items())):
    pts.sort(); ks=[p[0] for p in pts]; vs=[max(p[1],1e-18) for p in pts]
    ax[1].semilogy(ks, vs, marker='o', ms=2.5, label=f'$\\rho={rho}$')
ax[1].axhline(1e-12, color='k', ls=':', lw=0.8)
ax[1].set_xlabel('迭代步 $k$'); ax[1].set_ylabel('相对残差'); ax[1].set_title('(b) IR 残差历史')
ax[1].legend(fontsize=6.5, frameon=False)
fig.tight_layout(); save(fig,'fig2_dc_error')

# ---- fig3: iteration methods & dense boundary
im = load('iter_methods.csv')[0]
fig, ax = plt.subplots(1,2, figsize=(7.0,2.6))
names = ['Jacobi','Gauss–Seidel','CG']; vals = [int(im['iters_jacobi']), int(im['iters_gs']), int(im['iters_cg'])]
bars = ax[0].bar(names, vals, color=[C['orange'],C['green'],C['blue']], width=0.55)
ax[0].set_yscale('log'); ax[0].set_ylabel('迭代次数（达到残差 $10^{-10}$）')
ax[0].set_title('(a) 经典迭代法 $n=64$')
for b,v in zip(bars, vals): ax[0].text(b.get_x()+b.get_width()/2, v*1.25, str(v), ha='center', fontsize=8)
db = load('dense_boundary.csv')
kd = np.array([float(r['kappa']) for r in db]); it = np.array([float(r['iters']) for r in db])
er = np.array([float(r['err_ir']) for r in db]); ok = np.array([int(r['success']) for r in db])
ax[1].loglog(kd[ok==1], er[ok==1], 'o', color=C['blue'], label='达标')
ax[1].loglog(kd[ok==0], np.clip(er[ok==0],1e-16,1e16), 'x', color=C['red'], label='失效')
ax[1].axhline(1e-6, color='k', ls=':', lw=0.8)
ax[1].axvline(1e9, color=C['gray'], ls='--', lw=0.8); ax[1].text(1.2e9,1e-12,'失效边界',fontsize=7)
ax[1].set_xlabel(r'预设 $\kappa_2$'); ax[1].set_ylabel(r'前向误差'); ax[1].legend(fontsize=7, frameon=False)
ax[1].set_title('(b) 稠密 SPD 压力测试 $n=40$')
fig.tight_layout(); save(fig,'fig3_iters_boundary')

# ---- fig4: ODE convergence + waveform
oc = load('ode_convergence.csv')
h = np.array([float(r['h']) for r in oc])
fig, ax = plt.subplots(1,2, figsize=(7.0,3.0))
for key,lab,col in [('err_be','Backward Euler',C['orange']),('err_tr','Crank–Nicolson',C['green']),('err_rk4','RK4',C['blue'])]:
    y = np.array([float(r[key]) for r in oc]); p=np.polyfit(np.log(h),np.log(y),1)
    ax[0].loglog(h,y,'o-',color=col,label=(f'{lab}（斜率 {p[0]:.2f}）' if key!='err_gauss4' else f'{lab}（机器精度）'))
ax[0].set_xlabel('时间步长 $h$'); ax[0].set_ylabel(r'末时刻误差'); ax[0].legend(fontsize=6.5,frameon=False, loc='upper center', bbox_to_anchor=(0.5,-0.34), ncol=1)
ax[0].set_title('(a) ODE 时间离散收敛阶')
# waveform
G = np.zeros((48,48))
for j in range(48):
    G[j,j] = 2.0 if j<47 else 1.0
    if j<47: G[j,j+1]=G[j+1,j]=-1.0
from scipy.linalg import eigh, solve
w,Q = eigh(G); b=np.zeros(48); b[-1]=1; vss=solve(G,b)
vfun = lambda t: vss - Q@(np.exp(-w*t)*(Q.T@vss))
tt = np.linspace(0,2,400); vv = np.array([vfun(t)[-1] for t in tt])
ax[1].plot(tt, vv, color=C['purple'])
ax[1].set_xlabel('时间 $t$'); ax[1].set_ylabel(r'末端电压 $v_n(t)$'); ax[1].set_title('(b) 阶跃电流激励下的精确波形')
ax[1].grid(alpha=0.3)
fig.tight_layout(); save(fig,'fig4_ode')

# ---- fig5: quadrature + differentiation
qc = load('quadrature.csv'); dc = load('diff_convergence.csv')
h = np.array([float(r['h']) for r in qc])
fig, ax = plt.subplots(1,2, figsize=(7.0,3.0))
for key,lab,col in [('err_trap','复合梯形',C['orange']),('err_simpson','复合 Simpson',C['green']),('err_gauss4','复合 4 点 Gauss',C['blue'])]:
    y = np.array([float(r[key]) for r in qc]); p=np.polyfit(np.log(h),np.log(y),1)
    ax[0].loglog(h,y,'o-',color=col,label=(f'{lab}（斜率 {p[0]:.2f}）' if key!='err_gauss4' else f'{lab}（机器精度）'))
ax[0].set_xlabel('步长 $h$'); ax[0].set_ylabel('积分误差'); ax[0].legend(fontsize=6.5,frameon=False, loc='upper center', bbox_to_anchor=(0.5,-0.34)); ax[0].set_xticks([0.0125,0.025,0.05,0.1,0.2]); ax[0].set_xticklabels(['0.0125','0.025','0.05','0.1','0.2']); ax[0].xaxis.set_minor_formatter(mticker.NullFormatter())
ax[0].set_title('(a) 数值积分误差')
hd=np.array([float(r['h']) for r in dc])
for key,lab,col in [('err_forward','向前差分',C['red']),('err_central','中心差分',C['blue'])]:
    y=np.array([float(r[key]) for r in dc]); p=np.polyfit(np.log(hd),np.log(y),1)
    ax[1].loglog(hd,y,'o-',color=col,label=f'{lab}（斜率 {p[0]:.2f}）')
ax[1].set_xlabel('步长 $h$'); ax[1].set_ylabel('导数误差'); ax[1].legend(fontsize=6.5,frameon=False, loc='upper center', bbox_to_anchor=(0.5,-0.34)); ax[1].set_xticks([0.0125,0.025,0.05,0.1]); ax[1].set_xticklabels(['0.0125','0.025','0.05','0.1']); ax[1].xaxis.set_minor_formatter(mticker.NullFormatter())
ax[1].set_title('(b) 数值微分误差')
fig.tight_layout(); save(fig,'fig5_quad_diff')

# ---- fig6: transient mixed precision + timing
tm = load('transient_mp.csv'); tm_rows = load('timing.csv')
fig, ax = plt.subplots(1,2, figsize=(7.0,2.7))
t = np.array([float(r['t']) for r in tm]); e32=np.array([float(r['err_fp32']) for r in tm]); eir=np.array([max(float(r['err_ir']),1e-18) for r in tm])
ax[0].semilogy(t, np.maximum(e32,1e-18), color=C['red'], label='纯 FP32 每步求解')
ax[0].semilogy(t, eir, color=C['blue'], label='FP32 LU + IR')
ax[0].set_xlabel('时间 $t$'); ax[0].set_ylabel('波形最大误差'); ax[0].legend(fontsize=7,frameon=False)
ax[0].set_title('(a) 瞬态波形误差')
nn=np.array([float(r['n']) for r in tm_rows]); s=np.array([float(r['speedup_fp64_over_fp32']) for r in tm_rows])
ax[1].plot(nn, s, 'o-', color=C['green'])
ax[1].axhline(1.0, ls=':', color='k', lw=0.8)
ax[1].set_xlabel('稠密矩阵阶数 $n$'); ax[1].set_ylabel('FP64 / FP32 分解时间比')
ax[1].set_title('(b) CPU 上 LU 分解计时'); ax[1].grid(alpha=0.3)
fig.tight_layout(); save(fig,'fig6_transient_timing')
