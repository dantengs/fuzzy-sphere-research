# Parse the entire shipped Julia tree without executing entrypoints or tests.
# Meta.parseall can retain :error/:incomplete nodes; inspect them explicitly.
length(ARGS)==1 || error("Usage: check_syntax.jl SHIPPED_SOURCE_ROOT")
function require_complete_ast(expression,path)
    expression isa Expr || return
    expression.head in (:error,:incomplete) && error("Julia syntax error in $path: $expression")
    for argument in expression.args;require_complete_ast(argument,path);end
end
root=abspath(ARGS[1]);count=0
for (directory,_,files) in walkdir(root),file in sort(files)
    endswith(file,".jl") || continue
    path=joinpath(directory,file)
    require_complete_ast(Meta.parseall(read(path,String);filename=path),path)
    global count+=1
end
println("PASS_COMPLETE_SHIPPED_JULIA_SYNTAX files=$count root=$root")
