# Render QA

- Scope: exactly 97 N=8 rows, with spin <= 3 and full-precision Delta < 5.5.
- Layout: a single four-column appendix poster; no page-driven separator is inserted.
- Semantic QA: full rules are representation boundaries; solid/dashed short rules are generated only from explicit current/legacy parent-family fields. No Delta gap, nearest root, or bootstrap residual is used for an identification, family, or rule.
- Type QA: SVG is emitted with `svg.fonttype=none` so ordinary text remains editable; PDF uses TrueType font type 42; PNG and TIFF are exported at 600 dpi.
- Count QA: all inventory=180; paper view=97; K-supported candidates P*=15; K-descendant-dominated D=30; indeterminate ?=7; exact retained bootstrap edges=12.
