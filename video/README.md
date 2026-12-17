# 讲解视频

- `video.mp4`：成片，1920×1080，H.264/AAC，约 6 分 31 秒。
- `video.srt`：与成片同步的中文字幕（由 edge-tts 词边界导出后按片段偏移合并）。
- `script.md`：8 个片段的逐字稿。
- `make_slides.py`：用 Matplotlib 生成 8 张 16:9 幻灯片到 `slides/`。
- `audio/`：逐段配音（`zh-CN-XiaoxiaoNeural`，rate=+12%）；可用 edge-tts 重新生成。
- 合成流程：每段 `slide+audio` 用 ffmpeg 编码为 `seg_XX.mp4`（时长 = 音频 + 0.35 s），
  再用 `ffmpeg -f concat -safe 0 -i concat.txt -c copy video.mp4` 拼接。

重做（需要联网与 edge-tts）：

```bash
python3 make_slides.py
# 按 script.md 分段调用 edge-tts，生成 audio/XX.mp3 与 audio/XX.srt
# 再按上面的流程编码与拼接
```

若仅替换成员姓名，改 `script.md` 与 `make_slides.py` 封面文字后重做即可。
