# 数值分析课程项目：电路仿真中 MNA 方程组的混合精度 LU 求解

k 班 g 组（成员 A–F，提交前请在 `report/main.tex` 与 `video/script.md` 中替换真实姓名/学号）

## 交付物

| 内容 | 路径 |
|---|---|
| 报告 17 页 PDF | `report/main.pdf` |
| LaTeX 源码 | `report/main.tex`（xelatex 编译两次） |
| 程序 | `code/experiments.py`、`code/make_figures.py` |
| 数据 | `data/*.csv`、`data/summary.json` |
| 图件 | `figures/fig*.pdf` 与 `.png` |
| 讲解视频（6 分 31 秒，1920×1080，内嵌中文字幕） | `video/video.mp4` |
| 视频字幕 | `video/video.srt` |
| 视频讲稿与幻灯片源码 | `video/script.md`、`video/make_slides.py` |
| 完整提交包 | `NumericalAnalysis_submission.zip` |
| 提交前待填清单 | `SUBMISSION_CHECKLIST.md` |
| 依赖与构建 | `requirements.txt`、`Makefile` |

## 复现

```bash
cd code
python3 experiments.py     # 约 6 s，重建 data/
python3 make_figures.py    # 重建 figures/
cd ../report
xelatex main.tex && xelatex main.tex
```

依赖：Python 3.12、NumPy 2.4.4、SciPy 1.18.0、mpmath 1.2.1、Matplotlib 3.11；
中文字体 Noto Sans/Serif CJK SC；LaTeX 使用 ctexart 与 xelatex。

## 一键重做视频（可选）

```bash
cd video
python3 make_slides.py
# 音频由 edge-tts (zh-CN-XiaoxiaoNeural, rate=+12%) 生成到 audio/*.mp3
# 再按 script.md 的 8 个片段用 ffmpeg 合成；最终成片已随包提供
```

## 提交前必做

1. 替换模板中的成员 A–F 为真实姓名与学号（报告 author、表 7 分工表、脚本与封面）。
2. 若教师要求 “k班*组+类型” 格式，请在报告封面与文件名中改成对应的班号、组号与类型。
3. 打开 `report/main.pdf` 检查页数与排版；打开 `video/video.mp4` 检查音画。
4. 报告中的数值与 `data/` 一一对应，可直接答辩演示。
