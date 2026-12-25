using TOML
function convolution(a,b)
    out=Dict{Int,Int64}()
    for (i,x) in a,(j,y) in b;out[i+j]=get(out,i+j,0)+x*y;end
    out
end
function dimension_counts(N,q1=0,q2=0)
    leaf=[Dict{Int,Int64}() for _ in 0:N]
    for mask in 0:(1<<N)-1
        n=count_ones(mask)
        M=sum((2k-(N-1) for k in 0:N-1 if mask&(1<<k)!=0);init=0)
        leaf[n+1][M]=get(leaf[n+1],M,0)+1
    end
    total=Dict{Int,Int64}()
    for n3 in 0:N,n4 in 0:N
        n1=n3+q1;n2=n4+q2
        0<=n1<=N && 0<=n2<=N && n1+n2+n3+n4==2N || continue
        pair13=convolution(leaf[n1+1],leaf[n3+1])
        pair24=convolution(leaf[n2+1],leaf[n4+1])
        for (M,v) in convolution(pair13,pair24);total[M]=get(total,M,0)+v;end
    end
    Dict("N"=>N,"q1"=>q1,"q2"=>q2,"M0"=>get(total,0,0),
         "L0"=>get(total,0,0)-get(total,2,0),
         "L1"=>get(total,2,0)-get(total,4,0),
         "L2"=>get(total,4,0)-get(total,6,0))
end
rows=[dimension_counts(N,q,q) for N in 6:11 for q in 0:1]
result=Dict("scope"=>"Independent integer weight counting. Exact total-L multiplicities before discrete symmetry reduction, not a Hamiltonian calculation.","sectors"=>rows)
open(joinpath(@__DIR__,"dimension_counts.toml"),"w") do io;TOML.print(io,result;sorted=true);end
TOML.print(stdout,result;sorted=true)
