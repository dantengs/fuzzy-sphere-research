"""Replace only the initial AB sector policy. Keep the frozen solver and public g's."""
from pathlib import Path
import sys

from plans import validate
from policy import ROLES, digest, need, read, save


def filtered(original):
    need(original in ("small","warm","mid","hi","lo"),"unrecognized point")
    source = Path(original)/"plan.json"
    p = validate(read(source))
    need(p["settings"]["full_fci"] is True and p["source"]==digest("inputs.sha256"),"wrong baseline")
    p["name"] = name = original+"q"
    p["settings"]["full_fci"] = False
    p.update(original=str(source),original_hash=digest(source),generator=digest(Path(__file__)))
    if p["parent"]:
        need(original=="warm" and p["parent"]=="small","unexpected parent")
        p["parent"] = "smallq"
        p["parent_hashes"] = {r:digest(Path("smallq")/r/"result.json") for r in ROLES}
    validate(p)
    path = Path(name)
    path.mkdir()
    save(path/"plan.json",p)
    print(name,p["N"],p["g"],digest(path/"plan.json"))


if __name__=="__main__":
    filtered(sys.argv[1])
