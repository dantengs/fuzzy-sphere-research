# Final archive split preflight

**HOLD `rs2` before freezing.** The three requested fixes pass static review for the first group, but one campaign-wide blocker remains.

| Check | Disposition |
|---|---|
| Separate Slurm matrix gate authenticated before V2 staging | PASS |
| First-group V2 input isolation, excluding N=2 | PASS |
| Independent exact-rational replay, signed binary64 comparison, thresholds and assessment coverage | PASS |
| Public verification metadata | PASS |

**Blocker:** campaign.py line 135 (`campaign.py#L135`) requires each V2 archive individually to cover the entire group. The final group uses three separate archives, so its verification snapshot will fail. Require disjoint archive coverage whose union equals the planned sizes. Fix this before `rs2`, because the campaign freezes the verification source across groups.

I confirmed the first-group receipt matches its approved proof. Git and independent file hashing were unavailable, so I relied on dispatcher verification of `9d58c72`.

Blindness preserved. No scientific execution, physical data access, decryption, writes or cluster operations occurred. Raw outcomes remain unverified.

The prior scalar and protected-scale stages now check for disjoint coverage and the full union of the requested sizes separately for each input type, including all three high-N pole jobs.
