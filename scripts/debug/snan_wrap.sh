#!/bin/sh
# Run the executables under the signalling-NaN heap library (snanheap.c).
#
#   sh scripts/debug/snan_wrap.sh on    build the library if needed, move
#                                       src/oncvpspm.x to src/oncvpspm.bin and
#                                       put a wrapper script in its place that
#                                       preloads the library
#   sh scripts/debug/snan_wrap.sh off   put the real executable back
#
# With the wrapper in place every test script (scripts/run_*.sh) runs the
# executable with a heap full of signalling NaNs, without changing the
# scripts. The library is preloaded only into oncvpsp, not into the shell,
# awk or python of the scripts. On macOS this is also the only way through:
# SIP removes DYLD_INSERT_LIBRARIES when /bin/sh starts, so the variable has
# to be set by the command that runs the executable itself.
#
# Use it on a debug build (see scripts/debug/README.md). Run "off" before
# rebuilding: make would otherwise relink over the wrapper.

DIR=$(cd "$(dirname "$0")" && pwd)
SRC=$(cd "$DIR/../../src" && pwd)
case $(uname -s) in
  Darwin) LIB=$DIR/snanheap.dylib; VAR=DYLD_INSERT_LIBRARIES
          BUILD="cc -O2 -dynamiclib -o $LIB $DIR/snanheap.c" ;;
  *)      LIB=$DIR/snanheap.so; VAR=LD_PRELOAD
          BUILD="cc -O2 -shared -fPIC -o $LIB $DIR/snanheap.c -ldl" ;;
esac

is_wrapper() { [ -f "$1" ] && head -c 2 "$1" | grep -q '#!'; }

case ${1:-on} in
on)
  if [ ! -f "$LIB" ] || [ "$DIR/snanheap.c" -nt "$LIB" ]; then
    echo "$BUILD"; $BUILD || exit 1
  fi
  for x in oncvpspm oncvpspmx; do
    exe=$SRC/$x.x
    [ -f "$exe" ] || continue
    if is_wrapper "$exe"; then echo "$exe: already wrapped"; continue; fi
    mv "$exe" "$SRC/$x.bin" || exit 1
    printf '#!/bin/sh\n# signalling-NaN heap wrapper written by scripts/debug/snan_wrap.sh\n%s=%s exec %s "$@"\n' \
      "$VAR" "$LIB" "$SRC/$x.bin" > "$exe"
    chmod +x "$exe"
    echo "$exe: wrapped ($VAR=$LIB)"
  done ;;
off)
  for x in oncvpspm oncvpspmx; do
    if [ -f "$SRC/$x.bin" ]; then
      mv "$SRC/$x.bin" "$SRC/$x.x" && echo "$SRC/$x.x: restored"
    fi
  done ;;
*)
  echo "usage: sh $0 [on|off]"; exit 2 ;;
esac
