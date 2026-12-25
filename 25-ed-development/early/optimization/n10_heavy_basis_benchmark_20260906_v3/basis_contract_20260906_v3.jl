module N10HeavyBasisContract20260906V3
using SHA
export SCHEMA, ROOT_BASENAME, TASK_ID, SHARD_ID, E0, EXPECTED_DIMS, checked_root, checked_child, require_cgroup, sha256_file
const SCHEMA="dqcp-n10-heavy-basis-benchmark/20260906-v3"
const ROOT_BASENAME="n10_heavy_basis_benchmark_20260906_v3"
const TASK_ID=3; const SHARD_ID="n10_pair_05_06"; const E0=13.317396353877907
const EXPECTED_DIMS=Set([21794580,21770609])
function checked_root(path)
 root=normpath(abspath(path)); basename(root)==ROOT_BASENAME || error("wrong root")
 isdir(root) && !islink(root) || error("root missing/link")
 return root
end
function checked_child(rootpath,path)
 root=checked_root(rootpath); child=normpath(abspath(path)); rel=relpath(child,root)
 (rel=="." || rel==".." || startswith(rel,".."*string(Base.Filesystem.path_separator))) && error("path escape")
 cursor=child; while cursor!=root; islink(cursor) && error("ancestor link"); cursor=dirname(cursor); end
 return child
end
function require_cgroup()
 expected=get(ENV,"DQCP_V3_CGROUP",""); startswith(expected,"/sys/fs/cgroup/") || error("missing/root cgroup")
 isdir(expected) || error("missing cgroup")
 lines=filter(x->startswith(x,"0::"),readlines("/proc/self/cgroup")); length(lines)==1 || error("unified cgroup")
 got=normpath(joinpath("/sys/fs/cgroup",lstrip(split(only(lines),"::";limit=2)[2],'/')))
 got==expected || error("worker guard cgroup mismatch")
 return got
end
function sha256_file(path)
 isfile(path) && !islink(path) || error("invalid stable input")
 open(path,"r") do io; bytes2hex(sha256(io)); end
end
end
