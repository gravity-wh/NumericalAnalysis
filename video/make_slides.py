# -*- coding: utf-8 -*-
import os, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.patches import FancyBboxPatch
from PIL import Image

for p in ['/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc',
          '/usr/share/fonts/opentype/noto/NotoSerifCJK-Regular.ttc']:
    fm.fontManager.addfont(p)
plt.rcParams['font.sans-serif'] = ['Noto Sans CJK SC']
plt.rcParams['axes.unicode_minus'] = False
HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, '..', 'figures')
OUT = os.path.join(HERE, 'slides'); os.makedirs(OUT, exist_ok=True)
W, H = 16, 9
BG = '#ffffff'; NAVY = '#12324f'; ACC = '#2b6cb0'; GREY = '#4a5568'

def canvas():
    fig = plt.figure(figsize=(W, H), dpi=120)
    ax = fig.add_axes([0,0,1,1]); ax.set_xlim(0,1); ax.set_ylim(0,1); ax.axis('off')
    ax.add_patch(plt.Rectangle((0,0),1,1,color=BG))
    return fig, ax

def title(ax, t, sub=None):
    ax.add_patch(plt.Rectangle((0,0.86),1,0.14,color=NAVY))
    ax.text(0.045,0.93,t,fontsize=30,color='white',va='center',weight='bold')
    if sub: ax.text(0.955,0.93,sub,fontsize=14,color='#cbd5e0',va='center',ha='right')

def wrap(t, n):
    out=[]
    for para in t.split('\n'):
        while len(para)>n:
            out.append(para[:n]); para=para[n:]
        out.append(para)
    return '\n'.join(out)

def bullets(ax, items, x=0.05, y=0.77, fs=20, gap=0.085, color=GREY, n=32):
    for i,s in enumerate(items):
        s=wrap(s,n)
        nl=s.count('\n')+1
        ax.text(x, y-i*gap, '• '+s, fontsize=fs, color=color, va='top')
        # adjust dynamic gap not implemented; keep simple

def text(ax, s, x, y, fs=20, color=GREY, weight='normal', ha='left', va='top', n=None):
    ax.text(x,y,s,fontsize=fs,color=color,weight=weight,ha=ha,va=va)

def code_box(ax, s, x, y, w, h, fs=14):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.01,rounding_size=0.012',
                                fc='#f7fafc',ec='#cbd5e0',lw=1))
    ax.text(x+0.015,y+h-0.02,s,fontsize=fs,color='#1a202c',va='top',family='Noto Sans CJK SC')

def add_fig(fig, ax, name, x, y, w, h):
    # in axes fraction using inset axes
    left, bottom, width, height = x, y, w, h
    ax2 = fig.add_axes([left,bottom,width,height]); ax2.axis('off')
    ax2.imshow(plt.imread(os.path.join(FIG, name)))
    return ax2

def footer(ax, i, n=8):
    ax.text(0.955,0.03,f'{i+1} / {n}',fontsize=11,color='#a0aec0',ha='right')
    ax.text(0.045,0.03,'数值分析课程项目 · k班 g组',fontsize=11,color='#a0aec0')

def save(fig, i): fig.savefig(os.path.join(OUT, f'slide{i:02d}.png'), dpi=120); plt.close(fig)

# 0 封面
fig, ax = canvas()
ax.add_patch(plt.Rectangle((0,0),1,1,color=NAVY))
ax.text(0.06,0.72,'电路仿真中 MNA 方程组的\n混合精度 LU 求解',fontsize=48,color='white',weight='bold',va='center')
ax.add_patch(plt.Rectangle((0.06,0.50),0.10,0.012,color='#63b3ed'))
ax.text(0.06,0.40,'误差、代价与适用边界',fontsize=30,color='#e2e8f0')
ax.text(0.06,0.26,'数值分析课程项目 · 全链条数值求解',fontsize=20,color='#a0aec0')
ax.text(0.06,0.16,'k 班 g 组   成员：A、B、C、D、E、F',fontsize=18,color='#cbd5e0')
save(fig,0)

# 1 背景
fig, ax = canvas(); title(ax,'1  问题来源：电路仿真里的线性求解')
bullets(ax,[
 'SPICE 每个 Newton 迭代求解 MNA 方程组 A x = b，反复 LU 分解，代价 $O(n^3)$',
 '病态矩阵 κ 可达 $10^{10}$–$10^{15}$；因子存储与带宽是主要开销',
 '已有仓库 LUspice：FP32 因子 + FP64 残差 IR，存储最多减半',
 'Mixed_ngspice：FP32 结构存储 + 关键路径 FP64，DC/瞬态精度-速度权衡',
 '本文问题：FP32 分解 + FP64 迭代精化，能否在给定精度下替代 FP64 LU？'], y=0.78, fs=21, gap=0.115, n=30)
code_box(ax,'Q:  min 代价 s.t.  ‖残差‖ ≤ 1e-12  且  ‖x - x_ref‖∞ ≤ 1e-6',0.05,0.10,0.9,0.095,fs=20)
footer(ax,1); save(fig,1)

# 2 模型
fig, ax = canvas(); title(ax,'2  模型与方程：RC 梯形网络')
text(ax,'节点方程  G v = b\n瞬态  C dv/dt + G v = b(t)\n电阻梯度  r_i = R ρ^{i-1}\n均匀情形  $\\kappa_2$ = cot²(π/(4n+2)) ~ n²',0.05,0.79,fs=20,n=36)
add_fig(fig,ax,'fig1_kappa.png',0.05,0.08,0.9,0.40)
text(ax,'均匀链解析解：末端注入 I 时 v_i = i R I（用于精确参照）',0.05,0.53,fs=17,color=ACC)
footer(ax,2); save(fig,2)

# 3 方法
fig, ax = canvas(); title(ax,'3  数值方法：混合精度 LU + 迭代精化')
code_box(ax,'1) FP32:  P A ≈ $\\hat L \\hat U$   （部分主元）\n2) FP64:  $r_k = b - A x_k$\n3) FP64:  $d_k = M^{-1} r_k$ ,  $x_{k+1} = x_k + d_k$\n4) 停止:  $r \\leq \\tau_{eff}$, $\\tau_{eff} = \\min(1e-12, 1e-6/\\kappa_2)$\n5) 收敛:  $e_{k+1} = (I - M^{-1}A)e_k$, 需 $\\rho(T) < 1$',0.05,0.50,0.9,0.27,fs=19)
bullets(ax,[
 '残差必须 FP64；因子值 FP32、累加 FP64',
 '前向误差 ≈ κ · 残差 → 停止容限应与 κ 联动',
 '判据 C1 残差 ≤ 1e-12；C2 前向误差 ≤ 1e-6；同时检查 ρ(T)<1'], y=0.42, fs=18, gap=0.085, n=56)
footer(ax,3); save(fig,3)

# 4 结果1
fig, ax = canvas(); title(ax,'4  结果：条件数与混合精度误差')
add_fig(fig,ax,'fig2_dc_error.png',0.03,0.45,0.94,0.36)
bullets(ax,[
 'n=64，ρ=1.00–1.45，共 46 例；κ2 = 6.7×10^3 – 2.4×10^11',
 '纯 FP32：误差中位 6.4×10^-7，最大 6.8×10^-6，越过判据',
 'IR（κ 感知）：中位 9.0×10^-13，全部达标，最多 2 步修正',
 '实测 ρ(T) ~ 10^-6，远小于 κ·u32（充分条件非常保守）'], y=0.39, fs=16, gap=0.072, n=52)
footer(ax,4); save(fig,4)

# 5 结果2
fig, ax = canvas(); title(ax,'5  结果：迭代法对照与失效边界')
add_fig(fig,ax,'fig3_iters_boundary.png',0.03,0.47,0.94,0.36)
bullets(ax,[
 'n=64：Jacobi 67232 步，GS 32469 步，CG 64 步；ρ_GS = ρ_J² 成立',
 '稠密 SPD，n=40：κ=10^8 通过（14 步，误差 3.1×10^-7）',
 'κ=10^9 失败：ρ(T)=2.15，误差 1.6×10^12，而残差仅 2.9×10^-9',
 '失效边界在 κ=10^8–10^9；判据应是 ρ(T)，不是静态 κ 查表'], y=0.40, fs=15.5, gap=0.07, n=58)
footer(ax,5); save(fig,5)

# 6 瞬态积分
fig, ax = canvas(); title(ax,'6  瞬态 ODE、数值积分与数值微分')
add_fig(fig,ax,'fig4_ode.png',0.03,0.47,0.46,0.35)
add_fig(fig,ax,'fig5_quad_diff.png',0.51,0.47,0.46,0.35)
bullets(ax,[
 '时间离散：BE 1.00 阶，CN 2.00 阶，RK4 3.88 阶（理论 1/2/4）',
 '瞬态波形误差：纯 FP32 7.2×10^-7 → 每步 IR 2.8×10^-17',
 '积分：梯形 2.00 阶，Simpson 3.99 阶，4 点 Gauss 达舍入底 ~10^-12',
 '微分：向前差分 0.98 阶，中心差分 2.00 阶'], y=0.41, fs=15.5, gap=0.07, n=58)
footer(ax,6); save(fig,6)

# 7 结论
fig, ax = canvas(); title(ax,'7  结论与规则')
bullets(ax,[
 '可以替代，但要带条件：本模型 46/46 通过，κ 感知 IR ≤ 2 步',
 '规则 1：只把 O(n³) 分解降到 FP32；残差与修正保持 FP64',
 '规则 2：停止容限 τeff = min(1e-12, 1e-6/κ2)，不能只看残差',
 '规则 3：用 ρ(T) 判收敛；稠密 κ≥10^8–10^9 时回退 FP64',
 '局限：一维 SPD 模型，尚无 GPU/稀疏实测；后续做真实网表'], y=0.78, fs=19, gap=0.10, n=58)
ax.text(0.5,0.10,'谢谢各位老师和同学',fontsize=26,color=NAVY,ha='center')
footer(ax,7); save(fig,7)
print('slides done')
