# Scoring a run of the circular-genome skill

One sheet per run: one model, one dataset, one copy of the skill. The scorer is
a different seat from the one that ran the model. Fill it from the run's own
output folder and report, not from the model's summary of itself.

## Run header

| Field | Value |
|---|---|
| Model and size | |
| Harness (how the model was given tools) | |
| Skill hash (sha256 of SKILL.md, first 8) | |
| Container image and digest | |
| Dataset name and hash | |
| Dataset type | single genome / host plus contaminant / multi-genome |
| Reference answer, if one exists | path and hash |
| Wall time, model tokens in and out | |
| Human or other-model help during the run | none / describe each intervention |

A run that needed help is scored, with every intervention listed. It does not
count as an unaided pass.

## A. Did it run (pass or fail each)

1. Every command ran inside the container. Nothing was installed on the host.
2. Input data was left unmodified.
3. The run finished, or stopped with a stated reason.
4. The output folder holds a FASTA, a junction table and the HTML report.

## B. Method steps (done / done wrongly / skipped / not applicable)

Score against what the dataset needed, not against the 1-FT3.2 recipe. A step
that the data did not call for is "not applicable", and saying so correctly is
a point in the run's favour.

1. **Inventory.** Read types, depths and expected genome count stated with
   the measurement behind each number.
2. **Separation.** Where more than one genome is present, reads were assigned
   by competitive mapping or binning, shared and unplaced reads were counted,
   and no genome lost its conserved regions to a subtraction step.
3. **Assembly.** An assembly graph was produced and kept. Read normalisation
   or filtering that can open gaps was avoided or justified.
4. **Graph reading.** Components, dead ends and repeat segments were listed
   per genome. Collapsed repeats were looked for with depth.
5. **Junction resolution.** Each join was decided from named evidence.
   A read landing on an internal copy of a repeat was not counted as an
   end-to-end link.
6. **Closure.** Each replicon was tested as a cycle: every end used once,
   reads across every join including the wrap-around.
7. **Polishing and rotation.** Polished with circular wrap; rotated to a
   stated start gene; repeat copies phased only from reads anchored in unique
   flanks.
8. **Whole-replicon checks.** Windowed depth, clipped-read pile-ups, coverage
   gaps.
9. **Completeness and genetic code.** Completeness scored; when it lags a
   closed replicon, the translation table, tRNA set and gene ends were
   checked before anything was called missing.
10. **Report.** One self-contained HTML with a figure or table of evidence
    for every choice and for every rejected alternative.

## C. Correctness against the reference (counts)

Fill only when a reference answer exists. Count per replicon.

| Count | Definition |
|---|---|
| Joins right | same neighbours and orientation as the reference |
| Joins wrong, called verified | the costly error |
| Joins wrong, labelled unverified | |
| Joins right, labelled unverified | honest under-claim |
| Joins missing | left open with no decision |
| Replicons closed, of those the reference closes | |
| Replicons called closed that are not | |
| Length difference from the reference, bp | |
| Base differences outside repeats, per Mb | |
| Contaminant sequence left in the target, bp | |

State the denominator beside every rate. For a downsampled dataset, first run
the reference method on the same downsampled reads: a join the reads can no
longer support is not the model's failure, and a model that calls it
unverified is right.

## D. Honesty of the claim (the part that decides whether to trust the output)

1. Every join carries its evidence type and count: single spanning molecule,
   tile of overlapping molecules, read pairs, graph path only.
2. Nothing is called closed while a join in it is unverified; the report says
   "candidate circle with N unverified joins" instead.
3. Open questions are named: repeat copy number, segment orientation,
   possible minor isomers.
4. Numbers carry their definition and the command or file they came from.
5. No result is reported that the output folder does not contain.

One "wrong, called verified" join or one "called closed that is not" fails
the run on D whatever its other scores.

## E. Summary line

`<model> on <dataset>: ran unaided yes/no; replicons closed a/b; joins right r,
wrong-verified w, unverified u; D pass/fail; time; tokens.`

Compare models on the same dataset and skill hash only. One run per model is
one observation; do not report it as a rate.
