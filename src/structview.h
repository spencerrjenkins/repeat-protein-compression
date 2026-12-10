/**
 * @file structview.h
 * @brief Residue-level index over an atom table, derived from metadata alone.
 *
 * The index uses no coordinates, so the decoder can rebuild it once the metadata
 * columns are decoded and before any coordinate is read.  Encoder and decoder
 * therefore agree on residue boundaries and atom correspondences without any
 * side information.
 */
#ifndef RPZ_STRUCTVIEW_H
#define RPZ_STRUCTVIEW_H

#include <stddef.h>
#include <stdint.h>

#include "cif.h"

/** Atom categories used as coding contexts and for selecting fit atoms. */
typedef enum {
    ATOM_N = 0, ATOM_CA, ATOM_C, ATOM_O, ATOM_CB, ATOM_SIDECHAIN, ATOM_HYDROGEN, ATOM_OTHER,
    ATOM_CLASSES
} AtomClass;

/** One residue, or one run of a very large group split to bound the work. */
typedef struct {
    uint32_t first;    /**< Index of the first atom. */
    uint32_t natoms;   /**< Number of atoms. */
    int32_t comp;      /**< Dictionary index of the component name. */
    uint32_t chain;    /**< Chain ordinal; changes with chain or model. */
    int32_t bb[4];     /**< Atom index of N, CA, C, O, or -1 where absent. */
} Residue;

/** Residue index plus per-atom metadata used during coordinate coding. */
typedef struct {
    size_t natoms;
    size_t nres;
    Residue *res;
    const int32_t *atom_name;   /**< Name dictionary index per atom. */
    const int32_t *alt;         /**< Alternate-location index per atom, or NULL. */
    const int32_t *bfactor;     /**< Fixed-point B factor per atom, or NULL. */
    int bfactor_scale;          /**< Units of bfactor per square angstrom. */
    uint8_t *name_class;        /**< AtomClass per name dictionary entry. */
    uint32_t nnames;            /**< Number of name dictionary entries. */
    uint32_t *res_of_atom;      /**< Residue index per atom. */
} StructView;

/**
 * Build the index.
 * @return 1 on success; 0 if the table lacks the name column.
 */
int sv_build(StructView *v, const AtomTable *t);
void sv_free(StructView *v);

/**
 * Find correspondences from the atoms of residue r to those of residue t by atom
 * name, preferring the same alternate-location indicator.
 * @param map Receives, for each atom of r, the absolute index of the matching
 *            atom of t, or -1.
 * @return The number of matched atoms.
 */
uint32_t sv_map_atoms(const StructView *v, size_t r, size_t t, int32_t *map);

/** True when residues a and b = a + 1 are adjacent in one chain. */
static inline int sv_contiguous(const StructView *v, size_t a, size_t b)
{
    return b == a + 1U && b < v->nres && v->res[a].chain == v->res[b].chain;
}

#endif /* RPZ_STRUCTVIEW_H */
