// SPDX-License-Identifier: GPL-2.0-or-later
// (It is compiled together with the QCADesigner-E sources, which are GPL v2.)
//
// Headless QCADesigner(-E) simulation that dumps every trace (inputs, outputs,
// clocks) of an exhaustive-verification run as a tab-separated table; each
// input/output column is named kind:label@x,y with the cell's position.
// Usage: dump_sim -f design.qca -e BISTABLE|COHERENCE_VECTOR [-o options_file]
//                 [-s samples] [-k stride] [-r 0|1 (randomize cell order)] [-S seed] > out.tsv
// Defaults: QCADesigner's default bistable / coherence vector options.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <glib.h>
#include "fileio.h"
#include "design.h"
#include "global_consts.h"
#include "simulation.h"
#include "simulation_data.h"
#include "coherence_vector.h"
#include "coherence_vector_energy.h"
#include "bistable_simulation.h"
#include "objects/QCADCell.h"
#include "objects/QCADLayer.h"
#include "objects/QCADLabel.h"
#include "objects/QCADRuler.h"
#include "objects/QCADSubstrate.h"

extern bistable_OP bistable_options ;
extern coherence_OP coherence_options ;

int main (int argc, char **argv)
  {
  char *fname = NULL, *opts = NULL ; int engine = BISTABLE ; int samples = -1, stride = 1, randomize = -1, seed = -1 ;
  int i, j ;
  DESIGN *design = NULL ; simulation_data *sd = NULL ;
  for (i = 1 ; i < argc ; i++)
    {
    if (!strcmp (argv[i], "-f") && i + 1 < argc) fname = argv[++i] ;
    else if (!strcmp (argv[i], "-o") && i + 1 < argc) opts = argv[++i] ;
    else if (!strcmp (argv[i], "-s") && i + 1 < argc) samples = atoi (argv[++i]) ;
    else if (!strcmp (argv[i], "-k") && i + 1 < argc) stride = atoi (argv[++i]) ;
    else if (!strcmp (argv[i], "-r") && i + 1 < argc) randomize = atoi (argv[++i]) ;
    else if (!strcmp (argv[i], "-S") && i + 1 < argc) seed = atoi (argv[++i]) ;
    else if (!strcmp (argv[i], "-e") && i + 1 < argc)
      { i++ ; engine = !strcmp (argv[i], "COHERENCE_VECTOR") ? COHERENCE_VECTOR : BISTABLE ; }
    }
  g_type_init () ;
  qcad_design_object_get_type () ; qcad_layer_get_type () ; qcad_cell_get_type () ; qcad_label_get_type () ; qcad_ruler_get_type () ; qcad_substrate_get_type () ; qcad_stretchy_object_get_type () ; qcad_compound_do_get_type () ; qcad_do_container_get_type () ;
  if (NULL == fname || !open_project_file (fname, &design) || NULL == design)
    { fprintf (stderr, "cannot open %s\n", fname ? fname : "(none)") ; return 3 ; }
  { GList *l ; int nl=0, nc=0 ; for (l = design->lstLayers ; l ; l = l->next) { nl++ ; if (LAYER_TYPE_CELLS == QCAD_LAYER (l->data)->type) nc += g_list_length (QCAD_LAYER (l->data)->lstObjs) ; }
    fprintf (stderr, "layers=%d cells=%d inputs=%d outputs=%d\n", nl, nc, design->bus_layout->inputs->icUsed, design->bus_layout->outputs->icUsed) ; }
  if (BISTABLE == engine)
    {
    if (opts) { bistable_OP *bo = open_bistable_options_file (opts) ; if (bo) memcpy (&bistable_options, bo, sizeof (bistable_OP)) ; }
    if (samples > 0) bistable_options.number_of_samples = samples ;
    if (randomize >= 0) bistable_options.randomize_cells = randomize ;
    if (seed >= 0) srand (seed) ;
    bistable_options_dump (&bistable_options, stderr) ;
    }
  else
    {
    if (opts) { coherence_OP *co = open_coherence_options_file (opts) ; if (co) memcpy (&coherence_options, co, sizeof (coherence_OP)) ; }
    coherence_options_dump (&coherence_options, stderr) ;
    }
  sd = run_simulation (engine, EXHAUSTIVE_VERIFICATION, design, NULL) ;
  if (NULL == sd) { fprintf (stderr, "simulation failed\n") ; return 4 ; }
  printf ("sample") ;
  for (j = 0 ; j < sd->number_of_traces ; j++)
    {
    int nin = design->bus_layout->inputs->icUsed ;
    QCADCell *c = (j < nin) ? exp_array_index_1d (design->bus_layout->inputs, BUS_LAYOUT_CELL, j).cell
                            : exp_array_index_1d (design->bus_layout->outputs, BUS_LAYOUT_CELL, j - nin).cell ;
    printf ("\t%s:%s@%g,%g", QCAD_CELL_INPUT == sd->trace[j].trace_function ? "in" : "out", sd->trace[j].data_labels,
      QCAD_DESIGN_OBJECT (c)->x, QCAD_DESIGN_OBJECT (c)->y) ;
    }
  for (j = 0 ; j < 4 ; j++) printf ("\tclock%d", j) ;
  printf ("\n") ;
  for (i = 0 ; i < sd->number_samples ; i += stride)
    {
    printf ("%d", i) ;
    for (j = 0 ; j < sd->number_of_traces ; j++) printf ("\t%.5f", sd->trace[j].data[i]) ;
    for (j = 0 ; j < 4 ; j++) printf ("\t%.5g", sd->clock_data[j].data[i]) ;
    printf ("\n") ;
    }
  return 0 ;
  }
