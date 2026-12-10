#!/bin/bash
# Builds dump_sim against the QCADesigner-E sources (GPL v2), cloned next to this script:
#   git clone https://github.com/FSillT/QCADesigner-E.git
# Needs a C compiler and the GLib/GObject development files (e.g. libglib2.0-dev).
#   ./build_dump_sim.sh           -> dump_sim
#   ./build_dump_sim.sh --fixed   -> dump_sim_fixed, with bistable_convergence.patch applied to a
#                                    copy of the sources (the bistable engine then stops iterating
#                                    only when every cell has converged, as its comment says)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
SRC=$HERE/QCADesigner-E/QCADesignerE/src
OUT=$HERE/dump_sim
if [[ ${1:-} == --fixed ]]; then
    rm -rf "$HERE/work/QCADesigner-E-fixed"
    mkdir -p "$HERE/work"
    cp -r "$HERE/QCADesigner-E" "$HERE/work/QCADesigner-E-fixed"
    patch -d "$HERE/work/QCADesigner-E-fixed" -p1 < "$HERE/bistable_convergence.patch"
    SRC=$HERE/work/QCADesigner-E-fixed/QCADesignerE/src
    OUT=$HERE/dump_sim_fixed
fi
mkdir -p "$HERE/work"
cat > "$HERE/work/config.h" <<'H'
#define PACKAGE "QCADesigner"
#define VERSION "2.0.3"
H
cd "$SRC"
gcc -O2 -w -DSTDIO_FILEIO -DHAVE_CONFIG_H -DPACKAGE_DATA_DIR=\"/usr/share\" -DPACKAGE_LOCALE_DIR=\"/usr/share/locale\" \
  -I"$HERE/work" -I. -I.. $(pkg-config --cflags glib-2.0 gobject-2.0) \
  fileio.c fileio_helpers.c custom_widgets.c simulation.c simulation_data.c bistable_simulation.c \
  coherence_vector.c coherence_vector_energy.c design.c objects/QCADCell.c objects/QCADCompoundDO.c \
  objects/QCADDesignObject.c objects/QCADDOContainer.c objects/QCADLabel.c objects/QCADLayer.c \
  objects/QCADRuler.c objects/QCADStretchyObject.c objects/QCADSubstrate.c exp_array.c \
  objects/object_helpers.c hsl2rgb.c generic_utils.c graph_dialog_widget_data.c \
  "$HERE/dump_sim.c" -o "$OUT" $(pkg-config --libs glib-2.0 gobject-2.0) -lm
echo "built $OUT"
