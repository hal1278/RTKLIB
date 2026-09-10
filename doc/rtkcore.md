# rtkcore_df calculation engine

This branch adds an optional positioning engine derived from
`rtkcore_df` commit `3d5bae1daccf7416353b98a776ff7ed213c5f947` to RTKLIB
2.4.3 b34. The normal RTKLIB engine remains the default. The port is C99 and
keeps mutable calculation state in each `rtk_t`, so independent receivers do
not share the original program's global state.

## Supported processing

Set `pos1-engine=rtkcore` to select the engine. It supports:

- single-point positioning;
- forward DGNSS;
- forward, two-frequency kinematic RTK, with ambiguity resolution off or
  instantaneous;
- GPS, QZSS, Galileo, BeiDou, and GLONASS broadcast ephemerides;
- broadcast or disabled ionosphere correction, and the HEAD troposphere model
  (`saas`) or disabled troposphere correction;
- position and Doppler velocity output through the common `pntpos()` and
  `rtkpos()` APIs and the Linux `rnx2rtkp` and `rtkrcv` applications.

Unsupported combinations (backward/combined, static, moving-base, fixed,
PPP, non-broadcast ephemerides, dynamics, tides, interpolation, and other AR
modes) are rejected before processing instead of falling back silently.

The engine consumes the signal codes used by the active HEAD path: GPS/QZSS
L1C+L2L, Galileo L1C+L7Q, BeiDou L2I+L6I, and GLONASS L1C+L2P. The configured
RINEX code-selection options must expose these codes.

## Configuration

`data/rtkcore.conf` is a complete processing profile for the supplied
2026-06-17 rover/base RINEX data. New options are:

| Option | Default | Meaning |
| --- | ---: | --- |
| `pos1-engine` | `rtklib` | `rtklib` or `rtkcore` |
| `rtkcore-code-noise` | 0.5 m | initial code noise |
| `rtkcore-phase-noise` | 0.005 m | carrier-phase noise |
| `rtkcore-cn0` | 34.5 dB-Hz | signal threshold |
| `rtkcore-interval` | 0.2 s | satellite-position finite difference |

Example:

```sh
app/consapp/rnx2rtkp/gcc/rnx2rtkp -k data/rtkcore.conf \
  -o solution.pos ../data/20260617/G5_rov.obs \
  ../data/20260617/X5_base.obs ../data/20260617/G5_rov.nav \
  ../data/20260617/X5_base.nav
```

The public selector constants are `PENGINE_RTKLIB` and `PENGINE_RTKCORE`.
`rtkfree()` releases the engine context. A rejected epoch sets `SOLQ_NONE`,
reports an `rtkcore:` error, and resets the context so stale state is not used.

## Numerical fidelity and limits

The calculation bodies retain the HEAD equations, ordering, weighting, and
constellation-specific RTK selection behavior, including known weighting and
GLONASS behavior. The adapter converts RTKLIB observation/navigation records
to that model. RTKLIB readers, epoch pairing, output formatting, and status
covariance fields are not replacements for the original standalone parser.
`sol.qr` and `sol.qv` are therefore left zero because HEAD does not estimate
those covariances.

The replay oracle in `test/rtkcore/oracle.py` instruments an isolated checkout
of the pinned reference and compares every calculation boundary. See
`test/rtkcore/README.md` for the verification workflow and tolerances.
