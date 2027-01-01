# Capture file format

Captures are raw `.dat` files written by GNU Radio's file sink. They carry no
header — just interleaved little-endian `float32` pairs:

```
I0 Q0 I1 Q1 I2 Q2 ...
```

which is byte-identical to a flat `complex64` array. NumPy reads them
directly:

```python
import numpy as np
iq = np.fromfile("capture.dat", dtype=np.complex64)
```

and MATLAB reads the interleaved floats:

```matlab
fid = fopen('capture.dat', 'rb');
raw = fread(fid, Inf, 'float32');
fclose(fid);
samples = raw(1:2:end);   % LFRX is real-valued; signal is on I only
```

Because the LFRX daughterboard is real-valued, only the I stream carries
signal. The Q values exist because GNU Radio insists on complex samples, not
because there is quadrature information in them.

## Expected layout

The scripts default to a `data/` directory, which is gitignored:

```
data/
  fmcw/
    capture.dat        one continuous recording of a moving target
  sar/
    01.dat ... 20.dat  one capture per aperture position, in order
```

| | FMCW | SAR |
|---|---|---|
| Sample rate | 20 ksps | 48 ksps |
| Duration | 30–120 s continuous | ~1 s per position |
| Size | ~8 MB per 100 s | ~4 MB per position |

SAR filenames must sort in aperture order — `sar_preprocess.m` reads
`01.dat` through `NN.dat` and maps index to cross-range position, so a gap or
a misordered file shears the image.

## Recording your own

Open `acquisition/fmcw_capture.grc` in GNU Radio Companion, point the USRP
source at your device, set the file sink path, and run. The flowgraph shows a
live waterfall while it records, which is the quickest way to confirm the
mixer is producing a beat tone at all before you commit to a long capture.

For SAR, record one capture per position, moving the cart 4 cm between each
and keeping the radar pointed at the same scene throughout.
