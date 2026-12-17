# 数据文件说明

所有 CSV 均由 `code/experiments.py` 生成，固定随机种子（幂法 seed=1，稠密矩阵 seed=3），
统计量定义见报告第 2、4 节。

| 文件 | 实验 | 列说明 |
|---|---|---|
| `eigen_n.csv` | 均匀链条件数随规模变化 | `n`；`lam_min`、`lam_max`；`kappa_num`；`kappa_theory = cot²(π/(4n+2))`；`lam_formula_err` |
| `kappa_rho.csv` | n=64 几何电阻的条件数 | `rho`；`kappa` |
| `dc_scan.csv` | DC 混合精度扫描（46 例） | `rho`；`kappa`；`err_fp64`、`err_fp32`、`err_ir_res12`、`err_ir_kaware`（最大节点电压归一化前向误差）；`res_*`（相对残差）；`iters_*`；`rho_ir`、`norm_ir`、`growth`；`success`、`diverged`（0/1） |
| `ir_history.csv` | IR 残差历史 | `rho`；迭代步 `k`；相对残差 `relres` |
| `iter_methods.csv` | n=64 经典迭代法对照 | `kappa`；`rho_jacobi`、`rho_gs`；迭代次数 `iters_*`；前向误差 `err_*` |
| `dense_boundary.csv` | n=40 稠密 SPD 压力测试 | 预设 `kappa`；`iters`；`res_ir`；`err_ir`；`rho_ir`、`norm_ir`、`growth`；`success`、`diverged` |
| `ode_convergence.csv` | 瞬态时间离散 | 步长 `h`；BE/CN/RK4 末时刻误差 |
| `diff_convergence.csv` | 数值微分 | `h`；向前/中心差分误差 |
| `quadrature.csv` | 数值积分 | `h`；梯形/Simpson/4 点 Gauss 误差 |
| `transient_mp.csv` | 瞬态混合精度 | 时间 `t`；纯 FP32 与 IR 的波形最大误差 |
| `timing.csv` | 稠密 LU 计时 | `n`；`t_fp32`、`t_fp64`；时间比 |
| `summary.json` | 拟合与汇总 | 幂法/反幂法迭代步、λ 误差、ODE/积分/微分拟合斜率等 |

参照解：均匀 DC 用解析式 $v_i=iRI$；非均匀 DC 用 60 位 mpmath Thomas；稠密压力测试用 80 位 LU；
瞬态用对称特征分解的精确解。全部数据可一键重建：`make data figures`。
