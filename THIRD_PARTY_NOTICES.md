# Third-Party Notices for kd-kraken2 (KelpieTax)

`kd-kraken2` (`0.1.0rc1`, internal codename `KelpieTax`) is a Kairyu-DNA compatibility and RAM-budget derivative of upstream `DerrickWood/kraken2` (`2.17.2`, commit `8c190b1b668825935dbf6dee5f969227dc8269bb`).

## Upstream and Bundled Components

1. **Kraken 2 (`2.17.2`)**
   - Upstream repository: `https://github.com/DerrickWood/kraken2`
   - Pinned release tag / commit: `2.17.2` (`8c190b1b668825935dbf6dee5f969227dc8269bb`)
   - License: MIT License (see `LICENSE`)
   - Copyright: `Copyright (c) 2017-2023 Derrick Wood` (`Copyright 2013-2023, Derrick Wood <dwood@cs.jhu.edu>`)

2. **kseq.h (vendored in `src/kseq.h`)**
   - Upstream repository: `https://github.com/attractivechaos/klib`
   - License: MIT License
   - Copyright: `Copyright (c) 2008, 2009, 2011 Attractive Chaos <attractor@live.co.uk>`

3. **HyperLogLogPlusMinus (in `src/hyperloglogplus.h`, `src/hyperloglogplus.cc`)**
   - Origin: KrakenUniq taxonomic classification system (64-bit MurmurHash3 finalizer from `aappleby/smhasher`, public domain)
   - Copyright: `Copyright 2017-2018, Florian Breitwieser`
   - Distributed in upstream Kraken 2 under the repository MIT License.

4. **Dynamic Runtime Libraries**
   - `zlib` (`-lz`, zlib License) for `k2mask` compressed FASTA/FASTQ support.
   - OpenMP runtime: `libomp` on macOS Apple Clang (Apache-2.0 with LLVM Exception, Homebrew `libomp`) or `libgomp` on Linux GCC (GPL-3.0 with GCC Runtime Library Exception), with single-threaded fallback via `src/omp_hack.cc` when compiled with `KRAKEN2_DISABLE_OPENMP=1`.
