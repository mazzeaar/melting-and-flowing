#!/bin/sh

init_submodules() {
    echo "Initializing git submodules..."
    git submodule update --init --recursive
}

ensure_unix_tools() {
  if ! command -v brew >/dev/null 2>&1; then
    echo "brew not installed, please install brew first"
    return 1
  fi

  if ! command -v ninja >/dev/null 2>&1; then
    echo "Installing ninja..."
    brew install ninja
  fi
}

install_with_winget() {
  pkg_id="$1"
  if command -v winget >/dev/null 2>&1; then
    winget install --id "$pkg_id" --exact --accept-source-agreements --accept-package-agreements
  else
    echo "winget not found. Please install '$pkg_id' manually."
    return 1
  fi
}

ensure_windows_tools() {
  if ! command -v cmake >/dev/null 2>&1; then
    echo "Installing CMake..."
    install_with_winget "Kitware.CMake"
  fi

  if ! command -v ninja >/dev/null 2>&1; then
    echo "Installing Ninja..."
    install_with_winget "Ninja-build.Ninja"
  fi

  if ! command -v clang++ >/dev/null 2>&1; then
    echo "Installing LLVM (Clang)..."
    install_with_winget "LLVM.LLVM"
  fi
}

init_submodules

case "$(uname -s)" in
  MINGW*|MSYS*|CYGWIN*)
    OS_TYPE="windows"
    ;;
  *)
    OS_TYPE="unix"
    ;;
esac
echo "Detected OS: $OS_TYPE"

if [ "$OS_TYPE" = "windows" ]; then
  ensure_windows_tools
  echo "[Setup Done]"
  echo "Please restart Windows for the environment paths to take effect"
  echo "Start running the application using:"
  echo "  cmake --preset [release|debug]"
  echo "  ninja -C build/release"
  echo "  ./build/release/fluid_sim"
else
  ensure_unix_tools
  echo "[Setup Done]"
  echo "Start running the application using:"
  echo "  cmake --preset [release|debug]"
  echo "  ninja -C build/release && ./build/release/fluid_sim"
fi
