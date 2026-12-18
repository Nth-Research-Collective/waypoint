# Third-Party Dependencies and Licenses

Waypoint v0.1.0 vendors one third-party C/C++ dependency so builds and `waypoint bench` work offline against an exact pinned baseline without downloading code at build time. No other third-party runtime or build-time libraries are required beyond standard C/C++20 and POSIX system libraries.

## WFA2-lib (BiWFA)

- **Upstream repository:** `https://github.com/smarco/WFA2-lib`
- **Pinned version and commit:** `v2.3`, commit `f2f535b183ef3142c04a1428755dd2008b316ba7` (`2026-12-10T09:01:55Z`)
- **Distribution method:** Vendored directly in `third_party/WFA2-lib/` (not fetched at build time; source archive SHA-256 `f21beb1750d312944cc943272ad4731047b11bdf559adee6f9b7f0f88537a671`)
- **Usage in Waypoint:** Linked into `waypoint` as the exact global BiWFA fallback (`core/fallback.c`) and compiled into the standalone `waypoint-biwfa` binary used by `waypoint bench` and the 100,000-pair exactness fuzzer.
- **License:** MIT License (`Copyright (c) 2017 Santiago Marco-Sola`)
- **Redistribution compatibility:** Compatible with Waypoint's MIT License. The WFA2-lib MIT License permits redistribution and sublicensing alongside MIT-licensed code provided its copyright notice and permission notice remain included (preserved verbatim in `third_party/WFA2-lib/LICENSE` and reproduced below).

### Full WFA2-lib License Notice (`third_party/WFA2-lib/LICENSE`)

```text
MIT License

Copyright (c) 2017 Santiago Marco-Sola

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
