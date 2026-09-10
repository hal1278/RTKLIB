# rtkcore tests

Run builds and tests from the `rtkcore_df` Nix development shell required by
its `AGENTS.md`:

```sh
nix develop /path/to/rtkcore_df#clang --command make -C test/rtkcore test
RTKCORE_TEST_DATA=/path/to/data/20260617 \
  nix develop /path/to/rtkcore_df#clang --command test/rtkcore/build/test_engine
```

The first command checks configuration round trips, rejection of unsupported
options and bad epochs, numerical failures, lifecycle reset, and context
independence. With `RTKCORE_TEST_DATA`, it also processes 22 RINEX epochs and
interleaves two contexts to detect shared mutable state.

For a boundary-by-boundary comparison with the source calculations:

```sh
nix develop /path/to/rtkcore_df#clang --command \
  python3 test/rtkcore/oracle.py /clean/rtkcore_df /tmp/rtkcore-oracle
# Build and run /tmp/rtkcore-oracle/oracle using the reference repository's
# documented initial_setting task, then:
nix develop /path/to/rtkcore_df#clang --command make -C test/rtkcore \
  build/replay REPLAY_SOURCE=/tmp/rtkcore-oracle/replay.c
test/rtkcore/build/replay /tmp/rtkcore-oracle/records.bin
```

`oracle.py` refuses any reference HEAD other than
`3d5bae1daccf7416353b98a776ff7ed213c5f947`. Position fields use a 1 mm
tolerance, velocity fields 0.1 mm/s, and other floating-point state 1e-6;
integer and flag state is exact.
