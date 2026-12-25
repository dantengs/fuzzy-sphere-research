import io
p = r"X:\research\fuzzy sphere计算优化\b2b3_cluster\b2b3_post.sbatch"
s = io.open(p, encoding="utf-8", newline="\n").read()
old_o5 = """$J --startup-file=no --threads=4 --project=$DEPLOY $DEPLOY/test/o5.jl 2>&1 | grep -E "Test Summary|tests passed|Pass|Fail|Error" | tail -4"""
new_o5 = """$J --startup-file=no --threads=4 --project=$DEPLOY -e 'using Test, LinearAlgebra, O5Vector, FuzzySphereCore; include(ARGS[1])' $DEPLOY/test/o5.jl 2>&1 | grep -E -A2 "Test Summary|did not pass" """
assert s.count(old_o5) == 1
s = s.replace(old_o5, new_o5)
s = s.replace('grep -E "Test Summary|tests passed|Pass|Fail|Error" | tail -4',
              'grep -E -A2 "Test Summary|did not pass"')
io.open(p, "w", encoding="utf-8", newline="\n").write(s)
print("sbatch updated")
