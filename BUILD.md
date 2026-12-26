# Building `kopeka` from Source

`kopeka` is written in C++17 with `libminimap2` vendored under [`third_party/minimap2`](third_party/minimap2) and builds with zero external runtime dependencies beyond `zlib` (or `zlib-ng`) and `pthreads`.

## Prerequisites

- **C++17 compiler**: `clang++` (macOS / Linux) or `g++` ≥ 9 (Linux)
- **Build tools**: `make`
- **Libraries**: `zlib` (`zlib1g-dev` on Debian/Ubuntu) and `pthreads`
- **Optional (recommended)**: `zlib-ng` for 2–3× faster SIMD-accelerated FASTQ.gz decompression (auto-detected by `Makefile`; falls back cleanly to stock `zlib`)

---

## macOS (Apple Silicon `arm64` & Intel `x86_64`)

Install Xcode Command Line Tools (if not already installed) and optional `zlib-ng` via Homebrew:

```bash
xcode-select --install
brew install zlib-ng

git clone https://github.com/tseemann/kopeka.git
cd kopeka
make -j8
make test
```

- **Apple Silicon (`arm64`)**: Automatically enables ARM NEON SIMD for both `libminimap2` (`arm_neon=1 aarch64=1`) and `kopeka`'s banded affine-gap POA polisher.
- **Intel Mac (`x86_64`)**: To explicitly enable AVX2 SIMD for POA, build with:
  ```bash
  make -j8 EXTRA_CXXFLAGS="-mavx2"
  ```

---

## Linux (`x86_64` & `aarch64` / ARM64)

### 1. Install System Dependencies

**Ubuntu / Debian:**
```bash
sudo apt-get update
sudo apt-get install -y build-essential zlib1g-dev
```

**Optional — build & install `zlib-ng` (recommended for faster `.fastq.gz` reading on Ubuntu 24.04):**
```bash
sudo apt-get install -y cmake git
git clone --depth 1 --branch 2.2.4 https://github.com/zlib-ng/zlib-ng.git /tmp/zlib-ng
cmake -S /tmp/zlib-ng -B /tmp/zlib-ng/build -DCMAKE_INSTALL_PREFIX=/usr/local -DWITH_GTEST=OFF -DZLIB_ENABLE_TESTS=OFF
cmake --build /tmp/zlib-ng/build -j4
sudo cmake --install /tmp/zlib-ng/build
sudo ldconfig
```

### 2. Compile & Test

```bash
git clone https://github.com/tseemann/kopeka.git
cd kopeka

# Linux x86_64 with AVX2 SIMD (recommended for modern Intel/AMD CPUs):
make -j8 CXX=g++ EXTRA_CXXFLAGS="-mavx2"

# Linux x86_64 portable build (older CPUs without AVX2):
make -j8 CXX=g++ EXTRA_CXXFLAGS="-mno-avx2"

# Linux ARM64 (aarch64 — NEON SIMD enabled automatically):
make -j8 CXX=g++

# Run self-contained simulated regression tests (~3s):
make test
```

Verify the linked gzip library and compiled SIMD backend with:
```bash
./kopeka -V
# Example outputs:
# kopeka 0.1.0 (libminimap2 2.31-r1302, zlib-ng, NEON)
# kopeka 0.1.0 (libminimap2 2.31-r1302, zlib-ng, AVX2)
# kopeka 0.1.0 (libminimap2 2.31-r1302, zlib, scalar)
```

---

## Installing & Make Variables

```bash
make install PREFIX=/usr/local
# Or staged packaging install:
make install DESTDIR=/tmp/stage PREFIX=/usr/local
```

| Variable | Description | Default |
|---|---|---|
| `CXX` | C++17 compiler (`clang++` or `g++`) | `clang++` |
| `PREFIX` | Installation prefix (`$(PREFIX)/bin/kopeka`) | `/usr/local` |
| `USE_ZLIB_NG` | Auto-detect `zlib-ng` (`auto`), force off (`0`) | `auto` |
| `EXTRA_CXXFLAGS` | Extra compiler flags (e.g. `-mavx2`, `-march=native`) | *(empty)* |
| `EXTRA_LDFLAGS` | Extra linker flags (e.g. `-L/custom/lib`) | *(empty)* |

## Packaging Recipes

- **Bioconda**: [`packaging/bioconda/meta.yaml`](packaging/bioconda/meta.yaml) and [`packaging/bioconda/build.sh`](packaging/bioconda/build.sh)
- **Homebrew**: [`packaging/homebrew/kopeka.rb`](packaging/homebrew/kopeka.rb)
