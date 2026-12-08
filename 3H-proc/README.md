# process_3H.py

Processing of 3He-ingrowth (tritium) measurements: raw `*.3H` files in, tritiogenic
3He amounts out, for import into the database (which converts them to 3H
concentrations). Needs Python 3.8 or newer, no extra packages.

## Processing a run

    cd /folder/with/your/data
    python3 /path/to/NGprocessing/3H-proc/process_3H.py TR293

The output files are written to the folder you run it from (`--outdir` selects another
one). Run it from your data folder, not from inside this repository.

The input is the folder with the `*.3H` files of one run; its name is used as the run name.

The program asks you, in this order:

1. **Measurements:** overview; for samples without a lab code: ignore, or use as blank.
2. **Blanks:** statistics and guidance, then the 3He and 4He limits (default: median + 2 MAD of
   this run; or your own value),
   then a decision for every blank above them, and for any other blank you choose.
3. **Calibrations:** which to use.
4. **Excess He:** table of all samples; all are corrected with the air ratio, and you can
   give another 3He/4He ratio for any sample.
5. **Review:** write the results, redo a section, or quit.

Nothing is written before you confirm in step 5. Then import `NGDB_<nnn>.csv`
into the database.

All answers are saved in `<run>_decisions.json`. To repeat exactly the same processing:

    python3 /path/to/NGprocessing/3H-proc/process_3H.py TR293 --replay TR293_decisions.json

## Log file

Each processing saves `<run>_log_<time>.txt` with everything shown on screen, your
answers, the raw file checksums, the results and the processing record. The time in
the name keeps earlier logs from being overwritten. No log is written if you quit
without writing results.

## Calibration data

Taken from the raw files, not entered by hand: the 4He and 3He amounts of the standard
at cal #0 (`standard he 4`, `standard He 3` in the calibration files), the shot number
and the depletion factor per shot (`bottle` line).

## Blank decisions

For each blank you judge, its 3He/4He is compared with air and with the gas measured
before it. The air value in ion beam units is the 3He/4He signal ratio of the run's
calibrations, scaled from the standard's 3He/4He (raw files) to 1.384e-6.

| choice | meaning |
|---|---|
| keep | normal blank: the preceding sample is corrected with it |
| `u` | incomplete extraction: excess over the mean blank is added to the sample |
| `x` | discard; sample is corrected with the mean blank |
| `m` | sample is corrected with the mean blank; blank stays in the mean |

## Excess He

4He found in a sample was left from degassing the water, or came in through a leak.
The 3He that came with it is not from tritium and is subtracted.

All samples are corrected with the air ratio (3He/4He = 1.384e-6), unless you type
another ratio for a sample. Either way:

    result = 3He - ratio * 4He        (blank-corrected amounts; no correction if 4He <= 0)

With your own ratio you also give its uncertainty (a value or a percentage). It is
propagated into the error of the result: 4He * uncertainty of the ratio. No
uncertainty is assigned to the air ratio.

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

## Validation

See [VALIDATION.md](VALIDATION.md) for the comparison with the reference processing of TR287.

## Test

    python3 -m unittest discover tests

Run after every change. Measurement data do not belong in this repository, so the
TR287 reference data are kept elsewhere: in the folder given by the environment
variable `NGPROC_TESTDATA`, or else in `NGprocessing_testdata/3H-proc` next to the
repository folder. Without them, the TR287 tests are skipped.
