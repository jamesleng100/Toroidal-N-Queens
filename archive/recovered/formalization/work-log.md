# Toroidal N-queens work log

This log was reconstructed on 30 December 2026 from the [research conversation](chat_log_toroidal_queens.pdf), dated checkpoints, review reports and GitHub commits. Times are UTC. Entry numbers refer to the transcript. A time records when a result was reported or a checkpoint was written.

The [original prompt](ORIGINAL_PROMPT.txt) asks for a relative asymptotic for labelled toroidal boards. The main output is the [eight-page research draft](paper/elementary.pdf). The [contribution report](CONTRIBUTIONS.md) lists the agents and their contributions, including uncertain attributions.

## 29 December 2026

| Time | Work recorded | Evidence |
|---|---|---|
| 00:36–00:42 | Started the literature search and divided the initial work among Fourier analysis, structural estimates and matching enumeration. Located Green's problem 97 and reviewed the proposed analogy with Pei's work. | Entries 1–6 · [Survey](sources/literature.md) · [Pei notes](sources/pei.md) |
| 00:43–00:51 | Formulated the count as a squarefree coefficient. Combined the Gaussian integral, compatible quadratic phases and the sparse Fourier estimate in a first proof draft. | [Initial construction](checkpoints/root-01.md) · [First assembly](checkpoints/root-02.md) |
| 00:54–01:07 | Received the first reviews and derived the first relative correction $2/n$. Developed a connected expansion for the higher terms. Discarded a partial-count run after an overflow and switched to fraction-free elimination with checked exact division. | [Checkpoint 3](checkpoints/root-03.md) · [Reviews A](notes/referee_a.md), [B](notes/referee_b.md) and [C](notes/referee_c.md) |
| 01:39 | Built the first full manuscript. Recorded the factorial remainder estimate and the normalized cubic uniformity calculation. Replaced the interrupted count at order 25 with a search that could resume by branch. | [Checkpoint 4](checkpoints/root-04.md) · [Search driver](experiments/queens_resume.py) |
| 02:11–02:49 | Reviewed the exponential error bound, cross-checked the fourth correction and refined the bound on possible arithmetic factors. Distinguished the period of a density polynomial from the period after setting density to one. | [Checkpoint 5](checkpoints/root-05.md) · [Checkpoint 6](checkpoints/root-06.md) · [Period review](notes/periods_review.md) |
| 03:23 | Completed all 77 branches at order 25, obtaining 1,957,725,000 labelled boards. Recorded comparison counts and the finite calculations through the fifth correction. | [Checkpoint 7](checkpoints/root-07.md) · [Branches](experiments/branches25.csv) · [Comparison table](experiments/compare.csv) |
| 03:45–05:27 | Explored group extensions, extra directions and other boards. These investigations exceeded the requested scope. Their working versions are in the archive. | [Checkpoints 8](archive/checkpoints/root-08.md), [9](archive/checkpoints/root-09.md), [10](archive/checkpoints/root-10.md) and [11](archive/checkpoints/root-11.md) |
| 05:27–05:50 | The user redirected the project to toroidal queens. Reworked the short proof using a smooth Gaussian deformation and the third cyclic reviewer's cancellation argument. Two further readers checked the eight-page draft. | Entries 100–105 · [Cyclic review 3](notes/referee_cyclic3.md) · [Checkpoint 12](checkpoints/root-12.md) · [Review A](notes/review_elementary_A.md) · [Review B](notes/review_elementary_B.md) |
| 06:06–06:15 | The user requested verification, publication and closure. Rechecked the second correction, the 64 divisibility profiles and the numerical tables. Rebuilt both manuscripts and verified the GitHub upload. | Entries 115–120 · [Verification record](checkpoints/final.md) · [Proof release](https://github.com/jamesleng100/Toroidal-N-Queens/commit/83fc0b27a43f451683f294ebdb3bced1ed0066bf) |
| 23:51–23:55 | Collected the saved notes, older manuscript sections and computational attachments. Published 79 historical files and 55 shared dependencies, with an inventory. | Entries 121–126 · [Archive inventory](archive/inventory.tsv) · [Archive release](https://github.com/jamesleng100/Toroidal-N-Queens/commit/dda269475d8604b19466f62a0a2ee1467478a80a) |

## 30 December 2026

| Time | Work recorded | Evidence |
|---|---|---|
| 00:19–02:00 | Compiled the contribution report, checked its references against 47 distinct notes and uploaded the original prompt. Verified both files on GitHub. | Entries 127–136 · [Contribution commit](https://github.com/jamesleng100/Toroidal-N-Queens/commit/018967227ab0214a8ef14f11f0fb949b194bf8e5) · [Prompt commit](https://github.com/jamesleng100/Toroidal-N-Queens/commit/db30bfa712adfb0c518c3dee3e9cc0c7ccfc3474) |
| 02:28 | The user requested a PDF conversation log. The [transcript](chat_log_toroidal_queens.pdf) ends with that request. It contains 14 user messages, 120 assistant updates and three final replies. | Entry 137 · [Requested format](https://github.com/ckkogler/kk26-supplementary-material/blob/main/chat_log_dimension_papers.pdf) |
| 02:32 | The user also requested this work log. No earlier file with this name was located. Compiled the chronology from the records linked above and checked the transcript's entry order, speakers and timestamps against the saved conversation. | [Project checkpoints](checkpoints/) · [Archived checkpoints](archive/checkpoints/) |
| 02:49–03:11 | Started the Lean 4 project and checked the count, admissibility, phase classification and a conditional reduction. | [Initial formalization](https://github.com/jamesleng100/Toroidal-N-Queens/commit/67a9ebb92c6aec6aa68b463c85600f8cb0913c27) |
| 03:11–VERIFY_TIME | Proved the sharp relative asymptotic for all admissible orders. Built the library from source, checked the expanded theorem and replayed the proofs in a fresh Mathlib environment. | [Theorem](lean/ToroidalQueens/Sharp.lean) · [Verification](https://github.com/jamesleng100/Toroidal-N-Queens/actions/runs/VERIFY_RUN) · [Contributors](CONTRIBUTIONS.md#lean-formalization-on-30-december-2026) |

## Status at handoff

The draft gives $T(n)=e^{-3/2}n^3(n!)^3n^{-2n}(1+2/n+O(n^{-2}))$ for cyclic orders coprime to six. The [longer manuscript](paper/toroidal-queens.pdf) contains the alternative proof and higher corrections. The [fact graph](graph/README.md) identifies the inputs to each result. The reviews were performed by AI agents. The [Lean project](lean/README.md) verifies the leading term with relative error $o(1)$. The correction terms have no formal proof here. Human peer review remains outstanding.

For reproduction, use the [experiment guide](experiments/README.md) and [completed sampling table](experiments/samples_report.csv). The order-35 sample in the archive was interrupted and is excluded from the completed comparisons.
