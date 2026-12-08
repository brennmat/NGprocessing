# process_3H.py

Processing of 3He-ingrowth (tritium) measurements: raw `*.3H` files in, tritiogenic
3He amounts out, for import into the database (which converts them to 3H
concentrations). Needs Python 3.8 or newer, no extra packages.

## Processing a run

    python3 process_3H.py TR293.zip --outdir results

The program asks you, in this order:

1. **Measurements:** what to ignore; samples without a lab code (ignore, or use as blank).
2. **Blanks:** the 3He and 4He limits (sheet value, value from this run, or your own),
   then a decision for every blank above them, and for any other blank you choose.
3. **Calibrations:** which to use.
4. **Excess He:** the 4He limit, then the 3He/4He ratio for each sample above it.
5. **Review:** write the results, redo a section, or quit.

Nothing is written before you confirm in step 5. Then import `results/NGDB_<nnn>.csv`
into the database.

All answers are saved in `<run>_decisions.json`. To repeat exactly the same processing:

    python3 process_3H.py TR293.zip --outdir results --replay results/TR293_decisions.json

## Log file

Each processing saves `<run>_log_<time>.txt` with everything shown on screen, your
answers, the raw file checksums, the results and the processing record. The time in
the name keeps earlier logs from being overwritten. No log is written if you quit
without writing results.

## Standard gas

The 4He and 3He amounts at cal #0 are read from the headers of the calibration files
(`standard he 4`, `standard He 3`). `--std-he3 VALUE` replaces the 3He amount; this
is recorded in the log and reported as a warning.

## Blank decisions

| choice | meaning |
|---|---|
| keep | normal blank: the preceding sample is corrected with it |
| `u` | incomplete extraction: excess over the mean blank is added to the sample |
| `x` | discard; sample is corrected with the mean blank |
| `m` | sample is corrected with the mean blank; blank stays in the mean |

## Excess He

Either the air ratio (3He/4He = 1.384e-6) or a ratio you type in. With your own
ratio the calculation follows Excel column BY: 5e-11 ccSTP 4He is taken as air, the
rest has your ratio, and the error is enlarged.

## Calculation

1. Mean and standard deviation of all blanks not flagged `u` or `x`.
2. Calibrations referred to cal #0 (signal / depletion^cal#), averaged, minus the
   mean blank; with the standard amounts this gives ccSTP per A (4He) and per Hz (3He).
3. Sample blank correction, chosen from the flags of the following blank(s):
   `S-B1`, `S-mB`, `S+B1-2mB`, `S+B1-2B2`, `S+B1+B2-3mB`.
4. Conversion to ccSTP.
5. Subtraction of 3He belonging to residual 4He (air ratio, or manual ratio).

The constants are at the top of the script. If a change can alter results,
increase `VERSION`.

## Test

    python3 -m unittest discover tests

The TR287 tests check (replayed and interactive) that the program gives the same
results as the original Excel processing of that run. Run them after every change.
The reference data are not published: without `TR287.zip`, `TR287_decisions.json`
and `TR287_expected.csv` in `tests/`, those tests are skipped.

If constants are changed on purpose, these tests will fail until the reference
values are updated.
