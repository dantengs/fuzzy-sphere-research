# Local science-first pilot patch

Base source commit: `e71d71b5967b1b574f9a524cf2feccbf44b7a309`.

The first real N=6 F run completed both requested eigensystems, then failed
while serializing labels because `labels` was defined with two arguments but
called with three.  The local pilot source changes only that helper signature
and uses the explicit role argument in `operator_id`.

This local patched source is diagnostic until the same change is committed in
the authoritative repository and a fresh immutable control bundle is built.
