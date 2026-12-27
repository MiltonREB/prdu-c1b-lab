# MS21 — Exact upper-bound certificate for the Erdős minimum overlap constant

**Milton Roberto Escobar Brunaud** · 27 December 2026

**C1b ≤ 0.380854836214104437705687** (upward ceiling at 24 decimal places).

- Archival DOI: [10.5281/zenodo.25695088](https://doi.org/10.5281/zenodo.25695088)
- Mathematical note: [PDF](MS21_note.pdf) · [LaTeX source](MS21_note.tex)
- Exact certificate: [certificate.json](certificate.json)
- Immutable evidence: [C1b_MEB2026_MS21_RELEASE.zip](C1b_MEB2026_MS21_RELEASE.zip)
- Registry: [Erdős minimum overlap constant, C1b](https://teorth.github.io/optimizationproblems/constants/1b.html)

## Reproduce offline

Clone this public branch and run (Linux x86-64 or WSL, Python 3, GCC C++17, GMP development headers):

```sh
git clone --branch evidence/ms21 --single-branch https://github.com/MiltonREB/prdu-c1b-lab.git
cd prdu-c1b-lab/evidence/MS21
# Debian/Ubuntu dependencies, if not already installed:
# sudo apt-get install g++ libgmp-dev python3
python3 reproduce.py
```

Expected output:
```text
Release SHA-256 PASS
SHA256 PASS
PASS 998244353 876543 coefficients
PASS 1004535809 876543 coefficients
PASS 469762049 876543 coefficients
PASS 167772161 876543 coefficients
PASS 1224736769 876543 coefficients
PASS 2013265921 876543 coefficients
NTT/CRT uniqueness: PASS, zero discrepancies
Python direct checks PASS
Upper bound (ceiling) 0.380854836214104437705687
CERTIFICATE PASS
MS21 OFFLINE REPRODUCTION PASS
```

The reproduction script checks the exact archived ZIP hash, extracts it into a temporary directory, and runs the original published verifier (including its internal SHA-256 manifest). No network access is required after cloning and installing dependencies. The source files mirrored alongside the archive are included for convenient inspection; the replay uses the exact archive contents. An identical Zenodo ZIP can also be supplied with `--archive /path/to/file.zip`.

## Exact certification

| Parameter | Value |
|---|---|
| Cell count | 438272 |
| Denominator D | 18446744073709551616 (2^64) |
| Signed grid shifts | 876543 |
| Maximum numerator M | 28399627894504926183454203335819971735595860 |
| Exact quotient denominator | 74568116757586771129510057974167958785622016 |
| Maximizing shift | -51916 for H[i](D-H[i+k]); +51916 in registry convention |
| Witness SHA-256 | `8b9a60f66e3d350b13f5d76052f15b54ca56de2f3e72684a048ab106a40701ca` |

Range, mass, all grid shifts, GMP, 6-prime NTT/CRT and exact decimal ceiling are independently checked within the computational replay. Piecewise linearity extends the bound to every real translation. The result is an upper bound, not an optimality proof or a formalized theorem; no external independent verification is claimed.

## Archive integrity

- SHA-256: `5c76060d178b5a7cb00a39d0e3dd0f52f8ba50be3db4c85f40cfcfc7c6a47ccf`
- MD5 (matches the Zenodo draft file manifest): `239e930287493c9d0ece7583681276f6`
- Size: 2290656 bytes.

The deposited archive is retained byte-for-byte, including its pre-publication README. This companion README records the subsequent deposition and the licensing clarification.

## Attribution and licensing

MS21 numerically refines the Eren Ercan witness ([DOI](https://doi.org/10.5281/zenodo.25618379)), which descends from Filip Majchrzak ([DOI](https://doi.org/10.5281/zenodo.25584372)) and preceding constructions credited in the package. The upstream records are CC BY 4.0; applicable upstream notices and licenses are retained. The adapted witness and scientific note are CC BY 4.0. New verification software is MIT only, as specified in [LICENSE-verifiers.txt](LICENSE-verifiers.txt). The companion offline replay wrapper, reproduce.py, is also MIT (same copyright and license grant as the new verification software). This does not license any private search or optimization engine; those are not part of this repository branch. The numerical search, checking and text were prepared with OpenAI assistance under the author's direction. Independent external review is pending.

Citation: Escobar Brunaud, M. R. (2026). *An exact upper bound for Erdős's minimum overlap constant: MS21*. Zenodo. https://doi.org/10.5281/zenodo.25695088
