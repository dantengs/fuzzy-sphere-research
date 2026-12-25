# 把盲性更正写入专项台账和总账（只替换一条要点），然后由 build_ledger.py 重新生成。
OLD = '"性质沿用 v0.5.0 的说明：冻结后的方法修订，不是严格独立的盲分析。N12 无 stageB half（5824 在算）。"'
NEW = '"性质：冻结后的方法修订，不是严格独立的盲分析。11-02 核对会话记录：运行前已从项目文档读到部分论文数值、解盲汇总和 4 个原表空白项；未运行 unblind；配置和代码未受影响。代码审查和 Tcc 比对都不是盲的。详见 REPORT.md §8。N12 无 stageB half（5824 在算）。"'
for p in (r'E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101\ledger\ledger.toml', r'E:\CodeXFiles\fuzzy sphere计算事务\DQCP_ledger\ledger.toml'):
    t = open(p, encoding='utf-8', newline='').read()
    print(p[-40:], t.count(OLD))
    open(p, 'w', encoding='utf-8', newline='').write(t.replace(OLD, NEW))
