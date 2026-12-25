# 隔离环境搭建

依据：Claude Code 官方文档（permissions、sandboxing、memory，2026-11-02 读取）。
- Read/Edit 禁令只对内置文件工具、`cat`/`head`/`sed` 这类可识别的命令和重定向生效，对 Python、Julia 等自己打开文件的进程无效；文档没有提到 PowerShell cmdlet 也受约束。
- 沙箱只支持 macOS、Linux 和 **WSL2**。原生 Windows 上命令不受沙箱限制。
- CLAUDE.md 按工作目录逐级向上加载；自动记忆按项目存放在 `~/.claude/projects/<项目>/memory/`，可以用 `CLAUDE_CODE_DISABLE_AUTO_MEMORY=1` 或 `"autoMemoryEnabled": false` 关闭。

结论：只在原生 Windows 上写 deny 规则，做不到“真正拒绝”。角色会话要放进一台根本没有那些数据的“机器”。

## 1. 建一个专用 WSL2 发行版（一次性）

在 Windows PowerShell（管理员）里运行：

```powershell
wsl --install Ubuntu-24.04 --name BlindVerify
```

进入发行版后写 `/etc/wsl.conf`，然后在 Windows 上执行 `wsl --shutdown`，再重新进入：

```ini
[automount]
enabled = false          # 不挂载 C:、E:，角色会话看不到 Windows 上的任何项目文件
[interop]
enabled = false          # 不能调用 Windows 程序（powershell.exe 等）
appendWindowsPath = false
[user]
default = blind
```

在发行版里装 Claude Code 和 Julia、Python（S3、S4 小 N 现场计算要用），用独立账号登录。这个发行版的 `~/.claude` 是全新的：没有旧记忆、旧会话记录和用户级 skill。

验证：在发行版里执行 `ls /mnt`，应为空；执行 `cmd.exe` 应失败。

## 2. 每个角色一个目录

```
/home/blind/S0/  inputs/  outputs/  .claude/settings.json
/home/blind/S1/  ...
...
```

- 文件**只由你**从 Windows 侧通过 `\\wsl$\BlindVerify\home\blind\Sx\inputs\` 放进去，从 `outputs\` 取出来。
- 每次放进或取出都在 `PROTOCOL.md` 的登记表里记一行 sha256。
- 角色会话之间不共享目录。每个会话在自己的目录里启动：`cd /home/blind/Sx && claude`。

### settings.json 模板（S0–S5 用）

放在 `/home/blind/Sx/.claude/settings.json`：

```json
{
  "autoMemoryEnabled": false,
  "permissions": {
    "deny": [
      "WebFetch",
      "WebSearch",
      "mcp__*",
      "Read(//home/blind/S0/**)", "Read(//home/blind/S1/**)", "Read(//home/blind/S2/**)",
      "Read(//home/blind/S3/**)", "Read(//home/blind/S4/**)", "Read(//home/blind/S5/**)",
      "Read(//home/blind/S6/**)", "Read(//home/blind/answers/**)"
    ]
  },
  "sandbox": {
    "enabled": true,
    "failIfUnavailable": true
  }
}
```

- **把本角色自己的目录从 deny 列表里删掉**，其余角色的目录保留。
- `answers/` 放 S2 的密封答案包，任何角色都不能读。
- 文档只确认了 bare `WebFetch` 和 `mcp__*` 的写法，没确认 bare `WebSearch`。启动后用 `/status` 和 `/permissions` 核对实际生效的规则。
- 沙箱默认允许读机器上的大部分路径，所以真正起隔离作用的是“数据不在这台机器上”和“角色目录之间互相 deny”。最稳妥的做法是每个角色用一个独立的 Linux 用户（`adduser s1` …），把目录权限设为 700，并在该用户下运行 Claude Code。这样隔离由操作系统强制执行，不依赖 Claude 的规则。

### S6 的额外设置

- 只有 S6 的 HOME 里放集群 SSH 密钥，其余角色没有密钥，因此连不上集群。
- 最好请集群管理员开一个**只读暂存账号**，只能读 `/nfs/work/<暂存目录>`（由你放入代码、清单内的数据和解压出的测试数据）。账号做不到的话，`researcher` 账号能读到全部生产报告，这一环就只是流程约束；这时要求 S6 的每条 ssh 命令都记进日志（见 S6 提示词），事后由你抽查。
- S6 需要联网 ssh，沙箱的网络限制可能挡住 ssh。如果挡住，S6 只能在关闭沙箱的情况下运行，在登记表里注明这一点。

## 3. 本机原生 Windows 上不要启动角色会话

原生 Windows 上的会话能读到 `E:\CodeXFiles`、`E:\CCFiles`、`C:\Users\researcher\.claude\projects\`（含全部旧会话记录和记忆），也能调用会话管理工具搜索旧记录。所有角色会话都只在 BlindVerify 发行版里启动。
