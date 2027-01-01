# Acquisition

GNU Radio Companion flowgraphs for driving the USRP N210.

| File | Purpose |
|---|---|
| `fmcw_capture.grc` | USRP source → head → file sink, with a live waterfall. Records 2,000,000 samples (100 s at 20 ksps). |
| `loopback_test.grc` | Transmits a 1 kHz tone and displays the received spectrum. Bench check that the USRP transmits and receives before any RF hardware is attached. |

Only the `.grc` files are tracked. GNU Radio generates the Python from them,
so the generated scripts are build artifacts:

```bash
grcc fmcw_capture.grc      # emits fmcw_capture.py
```

Both flowgraphs address the USRP by hardware identifier — `addr=192.168.10.3`
for the capture graph, `serial=32AB4D9` for the loopback test. Change these to
match your device.

The receive chain expects an **LFRX** daughterboard, which is real-valued;
see [../docs/data-format.md](../docs/data-format.md) for why that matters when
reading the captures back.
