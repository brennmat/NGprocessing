# Validation of process_3H.py with run TR287

Date: 2026-12-08. Program version: 6.0.0.

## Reference

The earlier spreadsheet-based processing of run TR287 (19 samples, 19 blanks,
6 calibrations). The program was given the same raw files and the same decisions:

- calibration at step 6 ignored
- blanks at steps 3, 5, 20, 29, 31, 33, 41 and 43 flagged `u` (incomplete extraction)
- air 3He/4He ratio for the He correction of all samples

The comparison replays these decisions (`--replay`). Default blank limits are not
used: this run has poor blanks and other problems, so its decisions were made by hand.

## Results (all 19 samples)

| quantity | agreement with the reference |
|---|---|
| blank correction method | identical |
| 3He result and error, with the reference's 3He standard amount | within 0.0003 % |
| 3He result, with the standard amount of the raw files | 1.93 to 2.00 % lower |
| error, with the standard amount of the raw files | 1.93 % lower |

## Known differences

- **3He standard amount.** The program reads it from the calibration files
  (1.627661e-13 ccSTP at cal #0). The reference used 1.659718e-13 ccSTP. This is the
  reason for the difference of about 2 %. The amounts in the raw files are taken to be
  correct.
- **Depletion factor.** Raw files 0.99953105, reference 0.999531045. This causes the
  remaining difference of a few parts per million.
- **Own 3He/4He ratio** (not used in this comparison). The program applies the ratio to
  all 4He of a sample and propagates the uncertainty you give for the ratio. The
  reference method treated a fixed amount of the 4He as air and used a different error
  rule.

## Not covered by this comparison

Blank flags `x` and `m`, two-volume calibrations (`c2`), own 3He/4He ratios, and the
correction variants `S+B1-2B2` and `S+B1+B2-3mB`. The tests check the choice of the
correction method and the He correction, but not the numbers of the other cases
against an independent processing.

## Repeating it

    python3 -m unittest discover tests

The test `test_replay_matches_reference` repeats the comparison, using the reference's
3He standard amount. It needs the TR287 reference data, which are kept outside this
repository (see README).
