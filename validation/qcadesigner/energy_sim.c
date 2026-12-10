// SPDX-License-Identifier: GPL-2.0-or-later
// (It is compiled together with the QCADesigner-E sources, which are GPL v2.)
//
// Headless QCADesigner-E energy simulation: runs the coherence vector energy
// engine (coherence_vector_energy.c) in vector-table mode on the given input
// vectors and prints, for every simulated cell, the energy it dissipated to
// the bath, gave to the clock and gave to its neighbours in each of the clock
// cycles that QCADesigner-E itself reports (bins 2 .. diss_idx - 1, in eV),
// followed by the totals that QCADesigner-E prints. Cell lines read
// "cell  cell-layer  x  y  clock  diss_idx  bath ...  clk ...  io ...".
//
// Usage: energy_sim -f design.qca -v VECTORS [-T period_ps] [-R ramp_ps]
//                   [-t time_step_fs] [-u relaxation_fs] [-K temperature]
//                   [-c clock_type (0 GAUSS, 1 COS, 2 RAMP)] [-r 0|1] [-S seed]
// VECTORS lists one bit string per clock period, separated by commas, with
// one bit per input in the order of the design's bus layout (the input
// labels and positions are printed first). The simulation lasts one clock
// period per vector, so every vector is applied at the start of a period.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <glib.h>
#include "fileio.h"
#include "design.h"
#include "global_consts.h"
#include "simulation.h"
#include "simulation_data.h"
#include "vector_table.h"
#include "coherence_vector_energy.h"
#include "objects/QCADCell.h"
#include "objects/QCADLayer.h"
#include "objects/QCADLabel.h"
#include "objects/QCADRuler.h"
#include "objects/QCADSubstrate.h"

extern coherence_energy_OP coherence_energy_options ;

// Copy of the (file-local) per-cell state of coherence_vector_energy.c.
typedef struct
  {
  int number_of_neighbours ;
  QCADCell **neighbours ;
  int *neighbour_layer ;
  double *Ek ;
  double lambda_x, lambda_y, lambda_z ;
  double diss_bath, diss_clk, diss_io, diss_in, diss_out ;
  double Old_Gamma, Old_PEk_io, Old_PEk_in, Old_PEk_out ;
  double *Int_diss_bath, *Int_diss_clk, *Int_diss_io, *Int_diss_in, *Int_diss_out ;
  int diss_idx ;
  double old_next_clock_zone ;
  } energy_cell_model ;

#define EV 1.602e-19

int main (int argc, char **argv)
  {
  char *fname = NULL, *vectors = NULL ;
  double period = 4.0, ramp = -1.0, dt = 0.1, tau = 1.0, temperature = 1.0 ;
  int randomize = 1, seed = -1, clock_type = GAUSS ;
  int i, j, k, nvec = 0, nin ;
  DESIGN *design = NULL ;
  simulation_data *sd = NULL ;
  VectorTable *pvt = NULL ;
  GList *l ;
  char **vec = NULL ;
  double bath_all = 0, clk_all = 0, io_all = 0 ;

  for (i = 1 ; i < argc ; i++)
    {
    if (!strcmp (argv[i], "-f") && i + 1 < argc) fname = argv[++i] ;
    else if (!strcmp (argv[i], "-v") && i + 1 < argc) vectors = argv[++i] ;
    else if (!strcmp (argv[i], "-T") && i + 1 < argc) period = atof (argv[++i]) ;
    else if (!strcmp (argv[i], "-R") && i + 1 < argc) ramp = atof (argv[++i]) ;
    else if (!strcmp (argv[i], "-t") && i + 1 < argc) dt = atof (argv[++i]) ;
    else if (!strcmp (argv[i], "-u") && i + 1 < argc) tau = atof (argv[++i]) ;
    else if (!strcmp (argv[i], "-K") && i + 1 < argc) temperature = atof (argv[++i]) ;
    else if (!strcmp (argv[i], "-c") && i + 1 < argc) clock_type = atoi (argv[++i]) ;
    else if (!strcmp (argv[i], "-r") && i + 1 < argc) randomize = atoi (argv[++i]) ;
    else if (!strcmp (argv[i], "-S") && i + 1 < argc) seed = atoi (argv[++i]) ;
    }
  if (ramp < 0) ramp = period / 4.0 ;
  g_type_init () ;
  qcad_design_object_get_type () ; qcad_layer_get_type () ; qcad_cell_get_type () ; qcad_label_get_type () ; qcad_ruler_get_type () ; qcad_substrate_get_type () ; qcad_stretchy_object_get_type () ; qcad_compound_do_get_type () ; qcad_do_container_get_type () ;
  if (NULL == fname || NULL == vectors || !open_project_file (fname, &design) || NULL == design)
    { fprintf (stderr, "usage: energy_sim -f design.qca -v VECTORS [options]\n") ; return 3 ; }
  if (seed >= 0) srand (seed) ;

  nin = design->bus_layout->inputs->icUsed ;
  for (j = 0 ; j < nin ; j++)
    {
    QCADCell *c = exp_array_index_1d (design->bus_layout->inputs, BUS_LAYOUT_CELL, j).cell ;
    printf ("input\t%d\t%s\t%g\t%g\n", j, qcad_cell_get_label (c) ? qcad_cell_get_label (c) : "",
      QCAD_DESIGN_OBJECT (c)->x, QCAD_DESIGN_OBJECT (c)->y) ;
    }

  pvt = VectorTable_new () ;
  VectorTable_fill (pvt, design) ;
  vec = g_strsplit (vectors, ",", -1) ;
  for (k = 0 ; vec[k] ; k++)
    {
    if ((int) strlen (vec[k]) != nin) { fprintf (stderr, "vector %d has %d bits, the design %d inputs\n", k, (int) strlen (vec[k]), nin) ; return 3 ; }
    VectorTable_add_vector (pvt, k) ;
    for (j = 0 ; j < nin ; j++)
      exp_array_index_2d (pvt->vectors, gboolean, k, j) = ('1' == vec[k][j]) ;
    nvec++ ;
    }

  coherence_energy_options.T = temperature ;
  coherence_energy_options.relaxation = tau * 1e-15 ;
  coherence_energy_options.time_step = dt * 1e-15 ;
  coherence_energy_options.clock_period = period * 1e-12 ;
  coherence_energy_options.input_period = period * 1e-12 ;
  coherence_energy_options.duration = nvec * period * 1e-12 ;
  coherence_energy_options.t_slope_ramp = ramp * 1e-12 ;
  coherence_energy_options.algorithm = EULER_METHOD ;
  coherence_energy_options.clock_type = clock_type ;
  coherence_energy_options.randomize_cells = randomize ;
  coherence_energy_options.display_cell_diss = FALSE ;
  coherence_energy_options_dump (&coherence_energy_options, stderr) ;

  sd = run_simulation (COHERENCE_VECTOR_ENERGY, VECTOR_TABLE, design, pvt) ;
  if (NULL == sd) { fprintf (stderr, "simulation failed\n") ; return 4 ; }

  // Output polarizations at the end of every period (recorded samples).
  for (j = nin ; j < nin + design->bus_layout->outputs->icUsed && j < sd->number_of_traces ; j++)
    {
    QCADCell *c = exp_array_index_1d (design->bus_layout->outputs, BUS_LAYOUT_CELL, j - nin).cell ;
    printf ("output\t%s\t%g\t%g", sd->trace[j].data_labels, QCAD_DESIGN_OBJECT (c)->x, QCAD_DESIGN_OBJECT (c)->y) ;
    for (k = 0 ; k < nvec ; k++) printf ("\t%.4f", sd->trace[j].data[((k + 1) * sd->number_samples) / nvec - 1]) ;
    printf ("\n") ;
    }

  // Energies of every simulated cell, per reported clock cycle.
  // i counts the cell layers only.
  for (i = 0, l = design->lstLayers ; l ; l = l->next)
    {
    GList *o ;
    if (LAYER_TYPE_CELLS != QCAD_LAYER (l->data)->type) continue ;
    for (o = QCAD_LAYER (l->data)->lstObjs ; o ; o = o->next)
      {
      QCADCell *c = QCAD_CELL (o->data) ;
      energy_cell_model *m = (energy_cell_model *) c->cell_model ;
      if (QCAD_CELL_INPUT == c->cell_function || QCAD_CELL_FIXED == c->cell_function || NULL == m) continue ;
      printf ("cell\t%d\t%g\t%g\t%d\t%d", i, QCAD_DESIGN_OBJECT (c)->x, QCAD_DESIGN_OBJECT (c)->y, c->cell_options.clock, m->diss_idx) ;
      printf ("\tbath") ;
      for (k = 2 ; k < m->diss_idx ; k++) { printf ("\t%.6e", m->Int_diss_bath[k] / EV) ; if (!c->cell_options.ignore_energy) bath_all += m->Int_diss_bath[k] / EV ; }
      printf ("\tclk") ;
      for (k = 2 ; k < m->diss_idx ; k++) { printf ("\t%.6e", m->Int_diss_clk[k] / EV) ; if (!c->cell_options.ignore_energy) clk_all += m->Int_diss_clk[k] / EV ; }
      printf ("\tio") ;
      for (k = 2 ; k < m->diss_idx ; k++) { printf ("\t%.6e", m->Int_diss_io[k] / EV) ; if (!c->cell_options.ignore_energy) io_all += m->Int_diss_io[k] / EV ; }
      printf ("\n") ;
      }
    i++ ;
    }
  printf ("total\tbath\t%.6e\tclk\t%.6e\tio\t%.6e\n", bath_all, clk_all, io_all) ;
  return 0 ;
  }
