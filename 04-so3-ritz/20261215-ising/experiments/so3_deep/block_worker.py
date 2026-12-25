"""A worker can only construct its own predetermined matrices or calibrators."""
import contextlib
import hashlib
import io
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent


def raw(data):
    return dict(n=data["n"],columns=data["columns"],
                **{key:[list(map(str,row)) for row in data[key]] for key in ("G","H")})


def anchors(sizes, out):
    # Run the actual distributed CLI in its standalone directory first.
    import dimensions
    # The isolated worker directory is ephemeral. Only result.json may enter
    # the sealed private/ tree, whose complete membership is authenticated.
    path = out.parent.parent/"standalone.csv"
    stream = io.StringIO()
    args = ["--n",*map(str,sizes),"--out",str(path)]
    with contextlib.redirect_stdout(stream):
        if dimensions.main(args)!=0:
            raise RuntimeError("standalone CLI")
    table = path.read_bytes()
    sha = hashlib.sha256(table).hexdigest()
    if stream.getvalue().strip()!="WROTE "+str(len(sizes))+" SHA256 "+sha:
        raise ArithmeticError("standalone receipt")
    from so3_ritz.cli import document
    doc = document(sizes)
    if dimensions.encode(dimensions.compute([doc]))!=table:
        raise ArithmeticError("standalone result mismatch")
    # Limit the certified anchor to the fields the block audit reconstructs.
    # The original production document is kept by the isolated V1 campaign.
    for point in doc["points"]:
        del point["scalar"],point["moments"]["phi"]
        for item in ("roots","ranks","offsets"):
            del point[item]["phi1"],point[item]["phi2"]
    return dict(document=doc,standalone_sha256=sha)


def run(label,out):
    params = json.loads((HERE/"cases.json").read_bytes())
    sizes = params["sizes"]
    kind = params["kind"]
    if set(params)!={"kind","sizes"} or any(out.iterdir()) or not sizes:
        raise ValueError("inputs")
    if kind=="anchor":
        result = anchors(sizes,out)
    elif kind=="independent":
        from frontier import frontier
        from tcheck import tcheck
        result = dict(rows=[dict(n=n,T=list(map(str,tcheck(n))),
                     J=list(map(str,frontier(n)["J"]))) for n in sizes])
    else:
        rows = []
        for n in sizes:
            if kind=="explicit":
                from explicit import explicit
                item = dict(matrix=raw(explicit(n)))
            else:
                from so3_deep.projected import project
                if kind not in ("pole","all","shifted"):
                    raise ValueError("unknown trace")
                data,meta = project(n,trace=kind,accelerate=(kind!="all"),reverse=(kind!="pole"))
                item = dict(matrix=raw(data),cost=meta)
                if kind=="pole":
                    from so3_deep.ritz import solve_matrices
                    item["levels"] = solve_matrices(data)
            rows.append(item)
        result = dict(rows=rows)
    doc = dict(schema="so3-block/2",case=params,label=label,**result)
    with (out/"result.json").open("x",encoding="ascii") as f:
        f.write(json.dumps(doc,sort_keys=True,allow_nan=False,indent=2)+"\n")
