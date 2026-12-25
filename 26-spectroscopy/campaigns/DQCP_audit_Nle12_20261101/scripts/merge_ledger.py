# 把专项台账并入 DQCP 总账：先备份总账，追加课题 W10，更新相关待办与作业状态。
import os, re, shutil
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
M = r'E:\CodeXFiles\fuzzy sphere计算事务\DQCP_ledger\ledger.toml'
shutil.copy2(M, A + '/ledger/main_ledger_before_merge_20261101.toml')
t = open(M, encoding='utf-8').read()
if 'id = "W10"' in t: raise SystemExit('already merged')
s = open(A + '/ledger/ledger.toml', encoding='utf-8').read()
body = s[s.index('[[batch]]'):]
for a in ('A1', 'A2', 'A3', 'A4', 'A5'):
    body = body.replace(f'ws = "{a}"', 'ws = "W10"')
# 待办更新：按 id 定位块内字段
def set_todo(t, tid, nth, status, detail):
    idx = [m.start() for m in re.finditer(rf'^id = "{tid}"$', t, re.M)][nth]
    end = t.index('[[', idx)
    blk = t[idx:end]
    blk2 = re.sub(r'^status = ".*"$', f'status = "{status}"', blk, count=1, flags=re.M)
    blk2 = re.sub(r'^blocked_by = .*\n', '', blk2, flags=re.M)
    if re.search(r'^detail = ', blk2, re.M):
        blk2 = re.sub(r'^detail = "', lambda m: 'detail = "' + detail + ' 原说明：', blk2, count=1, flags=re.M)
    else:
        blk2 = blk2.rstrip('\n') + f'\ndetail = "{detail}"\n\n'
    return t[:idx] + blk2 + t[end:]
AUD = 'DQCP_audit_Nle12_20261101'
t = set_todo(t, 'T01', 0, 'done', f'11-01 完成：N12 主链 parity、fullQ、导出都已就绪并进入 blind_audit_v1（{AUD}）。')
t = set_todo(t, 'T03', 0, 'done', f'11-01 由 blind_audit_v1 完成，N12 用主链（{AUD}/blind/results/gate090）。')
t = set_todo(t, 'T04', 0, 'done', f'11-01 完成：blind_audit_v1 与 blind_v8 只差输入路径和 run_id（{AUD}/blind/config）。')
# 第一个 T06 是表 V，第二个才是 SSS
t = set_todo(t, 'T06', 1, 'done', f'11-01 查明没有异常：N5→N12 依次 −0.724、−0.325、−0.092、0.060、0.168、0.248、0.310、0.360，增量逐步变小。问题是 N 依赖强、外推不可靠。见 {AUD}/REPORT.md §6。')
# 作业状态
def set_job(t, jid, status, end_note):
    idx = t.index(f'id = "{jid}"\n')
    end = t.index('[[', idx)
    blk = t[idx:end]
    blk2 = re.sub(r'^status = ".*"$', f'status = "{status}"', blk, count=1, flags=re.M)
    blk2 = re.sub(r'^note = "', lambda m: 'note = "' + end_note + ' ', blk2, count=1, flags=re.M)
    return t[:idx] + blk2 + t[end:]
t = set_job(t, '5816', 'done', '11-01 核对日志：末尾 TARGETED_N11_JOB_ALL_PASS。')
t = set_job(t, '5821', 'done', '11-01 核对日志：末尾 LEAN_N12_WINDOWS_PASS L=0,1。')
t = set_job(t, 'v0.5.0 正式运行', 'done', '11-01 由 blind_audit_v1 完成（W10）。')
# meta
t = re.sub(r'^updated = ".*"$', 'updated = "2026-11-01（并入 N≤12 数据与代码审查专项台账，课题 W10；T01、T03、T04、SSS 待办关闭）"', t, count=1, flags=re.M)
t = re.sub(r'^queue_checked = ".*"$', 'queue_checked = "2026-11-01 21:04（一次性查询：本项目只有 5824 在算；5816、5821 已结束）。10-29 之后的补算另有台账 DQCP_vstmixing/supplement_plan_20261029/ledger.toml，未并入本账。"', t, count=1, flags=re.M)
# 课题放在最前面的 workstream 列表后也可以，TOML 允许追加
ws = '''

# ═════════════════════════════ W10 N≤12 审查（2026-11-01 并入）═════════════════════════════
[[workstream]]
id = "W10"
title = "N≤12 数据与代码审查"
goal = "按 N 整理并复制全部数据，核对本地与集群，以 Tcc 为标杆比对各版本，严格审查代码分支，用去重输入重跑全 N 盲分析。总报告：fuzzy sphere计算事务/DQCP_audit_Nle12_20261101/REPORT.md。"

'''
t = t.rstrip('\n') + ws + body
open(M, 'w', encoding='utf-8', newline='\n').write(t)
print('merged')
