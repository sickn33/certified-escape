# Tests of the localized comparison class

Use the proof of improved/limit/LIMIT.md with the 256 planes of the P family. Each plane is checked again after the localized history calculation. The clock, physical constants, terminal functional and differential tests are unchanged. The curves in this directory are new. No floor for the R inlet is assumed to remain true for the P inlet.

| Duration | Flight | Sign floor | Shifted ceiling | Strict floor | Strict ceiling |
|---:|---:|---:|---:|---:|---:|
| 0.05 | 816.981587 | 816.985883 | 817.000 | 817.011028 | 817.024 |
| 0.08 | 907.578521 | 907.583626 | 907.608 | 907.621889 | 907.643 |
| 0.10 | 966.197060 | 966.202616 | 966.224 | 966.249158 | 966.266 |
| 0.12 | 1023.749548 | 1023.755741 | 1023.806 | 1023.810287 | 1023.854 |

All dimensional entries are in m/s. Lower values are rounded down and upper values up. For each row the flight and shifted ceiling bound the physical optimum. The sign floor and shifted ceiling bracket the best possible output of the graph test at zero required margin. The strict floor and strict ceiling bracket the output at a required margin of 0.001. The strict ceilings are within 0.044 m/s of the best possible strict test with these exact data. Improving the representation alone cannot save that much while keeping the same rate and inlet constraints.
