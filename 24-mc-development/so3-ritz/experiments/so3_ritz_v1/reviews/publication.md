# Independent source review and post-publication blind acceptance

**审核结论：源码部分通过，原始结果审核受阻，暂不签发通过结论。**

| 核验项目 | 状态 |
|---|---|
| 28 个白名单文件、46 次摘要比对 | 通过 |
| spectrum3 的 19 个授权文件及摘要清单 | 通过 |
| 3 组生产与审核方案、19 个重叠尺寸 | 通过 |
| 两套归档、570 个预定数值字段 | 未核验 |
| 2 份报告、4 个图形文件 | 未核验 |

**静态审查发现的限制**

- `publish_dimensions.py:169–178` 仅归档筛选后的矩，无法单凭该包复算完整上游输入摘要。
- `plotcheck.py:85–89` 跳过少于三个标记的 PDF 坐标组。
- `publish_s.py:119–127` 未将全部绘图核验依赖纳入发布清单。

沙箱运行服务不可用，隔离 Python 的授权请求返回 `approval request failed`。分支沿用调度方核验记录。

盲态保持。未读取实际物理结果，未执行项目代码，未写入文件。

## Independent numerical acceptance

A separate clean reviewer wrote verify_release.py from the frozen file formats and mathematical definitions. It contains no project imports or expectations fitted to observations. The dispatcher executed its unmodified logic under Python isolation on the two actual publications in this worktree, with the following technical transcript.

```
python -I -B experiments/so3_ritz_v1/verify_release.py
PASS scalar=38 calibration=19 proofs=3 archives=2
```

This closes the table and plot checks left unexecuted in the source-only review above. Scope and limits are documented at the beginning of the script. Selected moments suffice to recalculate the published dimension rows. Full untrimmed authenticated producer streams require the sealed campaign. The local verifier does not itself re-authenticate the remote science jobs.
