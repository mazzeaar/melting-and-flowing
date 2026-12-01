# Melting and Flowing

Our implementation of the 2002 paper [Melting and Flowing](https://faculty.cc.gatech.edu/~turk/my_papers/melt.pdf).

## Setup
git clone ...

### MacOS
To set up the project you can simply run
```bash
./scripts/setup.sh
```

### Win
Install Visual Studio Build Tools with:
- Desktop development with C++
- MSVC-Buildtools
- Windows 11 SDK

Finally simply run this and restart Windows:  
(or do it manually with/without winget)
```bash
./scripts/setup.sh
```

Note: If installation succeeded but the command is unavailable, manually add the executable folder (such as \LLVM\bin) to your `Path` environment variable (User or System), then restart windows.

## todo
- user needs ninja, cmake, some cpp23 compiler (script for cpp23 and other health checks?)
- how to clone/init submodules
- presets, compile, run

## Getting started
### MacOS
```bash
cmake --preset release # or debug
ninja -C release && ./build/release/sim
```

### Win
```bash
cmake --preset release # or debug
ninja -C build/release 
./build/release/fluid_sim
```

Note: If multiple compilers are active, you may need to pass the compiler name or full path and delete the current build folder (e.g. release):

```bash
cmake --preset release `
    -DCMAKE_C_COMPILER=[Name/Path] `
    -DCMAKE_CXX_COMPILER=[Name/Path]
```

## Benchmark
Compile and run can be done with:
```bash
cmake --build --preset release --target fluid_benchmark
./build/release/benchmark/fluid_benchmark benchmark/configs/{BENCH_TYPE}.toml
```

Plots can be generated like:
```bash
python benchmark/plot.py {BENCH_TYPE}
```

Currently there is only one benchmark: 'basic'

## Integrate with your tools

## Collaborate with your team

