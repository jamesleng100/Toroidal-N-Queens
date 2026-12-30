# Recovered toroidal queens records

This supplement preserves research records from 29 and 30 December 2026. The [inventory](inventory.tsv) lists the source texts, outputs, reports and draft PDFs, including shared files that already had an identical copy on the [previous main branch](https://github.com/jamesleng100/Toroidal-N-Queens/tree/83b4e17ddec85103b7749abc94275087cd820438). It omits this guide and the inventory itself. The headings, dates, inventory, and event index were compiled during the later archival review.

## The first interval on 29 December

The [chronology](first-minutes/chronology.tsv) runs from 00:36:57.305 through 00:47:43.936 UTC. It indexes selected recorded events alongside entries 1–8 in the [public transcript](../../chat_log_toroidal_queens.pdf). The [original request](../../ORIGINAL_PROMPT.txt) gives the research directions. All events use recorded UTC times. Request times, return times and times of public updates can differ. A timestamp establishes when something appeared in the record. It cannot establish when someone thought of it.

| UTC | Record |
|---|---|
| 00:37:14–00:37:25 | The lead assigned the Fourier, structure and matching tasks. |
| 00:37:52.532 | A Fourier search query contained both `e -3/2` and `n³`. A search string alone gives no derivation. |
| 00:38:24.105 | Two Fourier queries included steepest descent, coefficient extraction, and high-dimensional contours. The results included DLMF §2.4. |
| 00:39–00:40 | The structure agent and lead requested passages from Pei. |
| 00:42:45.755 | Transcript entry 6 mentions the Gaussian integral, a contour change, quadratic phases and agreement on the local factor. |
| 00:43:24.917 | The lead submitted the [first checkpoint](first-minutes/checkpoints/root-01.md) and [graph](first-minutes/graph/root.tsv). R2 and R3 are marked as conjectures. |
| 00:43:27–00:46:31 | The [Fourier note](first-minutes/proofs/fourier_sparse.md) and [structural lemmas](first-minutes/proofs/structure-gradient-stability.md) took their recorded form. See [F1–F4](first-minutes/graph/fourier.tsv) and [S1–S3](first-minutes/graph/structure.tsv). |
| 00:45:24–00:47:27 | The lead wrote the [contour proof](first-minutes/proofs/contour.md) in three parts. |
| 00:46:03–00:47:20 | The [saved comparisons and coefficient calculation](first-minutes/experiments/) follow the prediction. |
| 00:47:38 | The matching agent completed the [partial matching draft](first-minutes/proofs/matching_partial.md). The lead read the contour proof and three graph files. |
| 00:47:43.936 | Transcript entry 8 states the candidate formula and calls it provisional. |

The chronology transcribes selected search strings, a structure progress message and the short public messages. Other details are descriptions. The message call entries record the sender, destination and time only. They establish no particular content, receipt time or priority. Repeated inherited copies of an event have been omitted. This is a selective index of activities, without private reasoning or raw session records.

### How the texts were recovered

* The [files from the first interval](first-minutes/) use the original document bodies from recorded writes and file reads. The earliest graph was checked against the 00:47:38 return. The Fourier note was checked against both the 00:44:37 and 00:47:32 returns. The structural note comes from the 00:47:32 return. The contour draft matches its three writes and the 00:47:38 return. The matching note combines the four writes and matches the released copy.
* [Intermediate versions](first-minutes/partials/) include an early read of the sparse note, a saved piece of the matching proof and the structural draft before its update. [Undispatched drafts](first-minutes/not-dispatched/) are document or program text supplied to requests recorded as aborted before dispatch. These requests did not write those files or perform those calculations. A later request sometimes used identical text. These records alone say nothing about why a request stopped.
* Shell and tool wrappers have been left out. Inline calculations are preserved as source snippets with their numerical output separated from directory listings, timings and other files that were displayed with them. No mathematics or experiments were rerun to create this supplement.

## Evidence after the interval

| UTC on 29 December | Record |
|---|---|
| 00:48:00–00:54:54 | [Follow-up calculations](follow-up/experiments/) and [early proof and review texts](follow-up/proofs/). The matching review preserves its first two writes before a later edit. |
| 00:51:21.772 | A [new root graph](follow-up/graph/root.tsv) changes R2 and R3 to “proved”. The [second checkpoint](follow-up/checkpoints/root-02.md) explains the draft status of that word. |
| 00:54:02.584 | The structure agent submitted its [Pei comparison](follow-up/notes/structure-pei.md) and [review](follow-up/checkpoints/structure-01.md). |
| 01:05:21.624 | A lead search included “gradient”, “complex gaussian”, “permanents”, “low complexity” and “Chatterjee Dembo”. |
| 01:47:53.676 and 01:52:01.135 | The lead wrote and extended the [Pei reading notes](follow-up/sources/pei.md). The opening table attributes the search for phase orbits to the proposed comparison. |
| 02:12:36.718 and 02:13:12.199 | Lead searches on nonlinear large deviations and gradient complexity named Chatterjee and Dembo, then Eldan. |
| 02:15:27.711 | The [literature section](follow-up/sources/literature-excerpt.md) described the nonlinear large-deviations papers as context. |

The follow-up directory collects versions from different times, including documents that were subsequently corrected. The timestamps date evidence and do not establish personal influences or independence.

## Further records

* The [agent reports](agent-reports.md) preserve 47 final responses from 41 agent task names, in order of their recorded timestamps. I located 44 named agent tasks in this project. I could not identify a separate final response for `board_audit`, `poly_audit` or `square_audit`. That leaves open what they contributed elsewhere.
* [Transcript materials](transcript/) contain the 137 public entries underlying the previously released PDF, its formatter and the TeX source. The public conversation ends at the request for that PDF. [Earlier documentation](prior-documents/) predates the Lean update.
* [Formalization materials](formalization/) include mathematical plans, progress notes, a heat comparison review, early documentation and the saved output of check 22. The two files named as excerpts retain project material from notes that also contained operational instructions. The inventory identifies the included lines. The draft work log contains an unresolved time placeholder. See the [published work log](../../work-log.md) for the final version.
* [Experimental materials](experiments/) include working code, intermediate tables and independent checks. Some programs assume the original working paths or depend on local inputs. This collection omits scratch binaries, caches, bulk intermediate enumeration data, temporary build files and unrelated material.
* [Earlier compiled manuscripts](draft-pdfs/) include work on extensions that was already present in the project archive as source. Historical drafts may be incomplete or superseded. See the [release](../../README.md) for the finished project.

Historical file names, paths, statements and review judgments have been kept as written. Some relative links point to locations in the original project tree and may be broken here.
