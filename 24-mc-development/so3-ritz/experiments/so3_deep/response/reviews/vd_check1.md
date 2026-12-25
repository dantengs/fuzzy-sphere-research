# Blinded independent review of vd_check1

**Blind audit verdict — `vd1` / `vd_check1` cleared for the next submission. Publication clearance withheld pending one checker fix.**

### Verification completed

- All 31 frozen response source hashes and 26 capped source hashes matched.
- Independently reconstructed six manifests, including both capped anchor stages and the preceding response gate. All matched.
- Reconstructed all four current worker freezes and receipts using the supplied ciphertext digests. All matched.
- Confirmed successful measurement jobs `30453–30455`, comparison job `30460`, and archive verifiers `30456` and `30462`. Comparison followed measurement completion.
- Confirmed empty measurement input maps and exact binding of both approved capped anchors exclusively to the comparison job.

The mathematical review found no blocking defect in the analytic seeds, symmetry projection, unrestricted residual and contact insertions, density reconstruction, independent explicit geometry, or retained-space variational transformation. I found no evidence of target substitution or feedback into measurement selection.

### Release blocker

verify_release.py:92–94 (`verify_release.py#L92`) omits `capped/design.md` from the expected capped publication source inventory. publish_capped.py:169–171 (`publish_capped.py#L169`) includes it.

The checker therefore expects 47 source entries where the publisher specifies 48. Its exact equality assertion at line 166 will reject the archive. Add `design.md` to the capped `pub` set. This correction does not require changing the scientific workers or repeating this wave.

### Evidence and limitations

The independently computed `vd_check1` proof SHA-256 is

`5dd12ca765f0e199cf5c74ae97503d25141ad97bc1e9bad57fe446d4563d8539`

Git access was restricted, so I relied on dispatcher-confirmed branch ancestry. I independently checked the authorized metadata and source bytes. Archive contents and ciphertext hashes rely on the supplied streaming verification. Physical outputs, native binaries and private material were not opened or executed.

The two streaming routes share projection machinery. The explicit neutral-space implementation provides the separate geometry check for this wave. Direct physical-data verification remains outside this blinded review.

**No writes, scientific calculations, network operations or unblinding occurred.**

## Full archive checks

Dispatcher executed [the independent streaming implementation](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/verify_seals.py) from commit 888613d. All tar members, raw headers, padding and individual ciphertext hashes passed. A second complete archive digest from Get-FileHash matched. No ciphertext decryption was performed by either checksum tool.

~~~text
python -I -B -S experiments/so3_deep/verify_seals.py response vd1
PASS vd1 3 dd475f60d142bbe401880f36477a71438ca4b2232ac726547812d1d7ebf666b4 97688998f48d001f48ea4eded8d070da3220cde04fe19a81005fb8129f859323 dfe00b2313a7c5f2f27b61d7edb244982d17df4421d84f0f090f99ba3cf81ba0 {"vda5":{"ciphertext":"2c144e4ef2f1b8b3467673cde5cf397bebbcabd1ffb0ac2dbf941d4759f6076b","freeze":"10c320d155535d0e1ee07063d921e0962f9ccd6f834b01d51ccc5fd8b3fec20a","receipt":"9f44b362b2c88ef20bf170b0d7c3a413389499ac768f35203a92f52bc9ccc342"},"vdb5":{"ciphertext":"93f83056d575f314aecc663346f155cfa022e6cd6e8f50feb19120b7a4e59ee9","freeze":"ddb575db77abddf6e3dce6144adef36045a7d2837763684da32242a007eacb5d","receipt":"38f93fd872539f5b35392fdb5f9f888b0ebda5dd31dd54b2af5bbafcf9ea3b14"},"vde":{"ciphertext":"d752c0374dc6b1741c6a072f2e3f5a83c189ef8882678ecf94a4925aa0a994c3","freeze":"10f1b00a8e9cab37e7a5801c67dd6c3635ee2234d704ff4d7e6f9a1467838193","receipt":"bee8b565dd9a5514554a0b16f8b8d519e09d8669dd724b61ebdd49e7d749549c"}}
python -I -B -S experiments/so3_deep/verify_seals.py response vd_check1
PASS vd_check1 1 b9aac7b1f0fe4b662b6c61b4132aa901e43cf19a56ebf138e272ef0432cf0508 347c493707c7974b2e6114fdb1d79057cf963f559efa029e78ffe9f7ffb24327 b163d23bdcba86d8f2b4324695159e5a49415a6dc99e464c7499219bf880275f {"vdverify":{"ciphertext":"d52e62a37b18935edfb5c6604eb49a62823775772b0cb5b25fb07e727746c11d","freeze":"7ad80f77f9cb3323ebbbe2d86c8daa4ad008c18584ff24a26c4b8af0db4e26f6","receipt":"a3f3ebcbf03dbb3f4b2a907796519f86fe2590325618a6109848aa70d858caa7"}}
~~~

The missing capped design.md inventory key is now required in the release checker. No measurement, sealed evidence, or numerical tolerance changed. The final proof must still authenticate every source and file before unmasking.
