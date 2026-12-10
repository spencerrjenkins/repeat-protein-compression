/**
 * @file structview.c
 * @brief Implementation of the residue index.
 */
#include "structview.h"

#include <stdlib.h>
#include <string.h>

#include "rpz_common.h"

enum { MAX_GROUP_ATOMS = 512 };

/** Classify an atom name, ignoring CIF quoting. */
static AtomClass classify_name(const char *name)
{
    char buf[8];
    size_t n = strlen(name);
    if (n >= 2 && (name[0] == '"' || name[0] == '\'')) {
        name++;
        n -= 2;
    }
    if (n == 0 || n >= sizeof(buf)) {
        return ATOM_OTHER;
    }
    memcpy(buf, name, n);
    buf[n] = '\0';
    if (strcmp(buf, "N") == 0) {
        return ATOM_N;
    }
    if (strcmp(buf, "CA") == 0) {
        return ATOM_CA;
    }
    if (strcmp(buf, "C") == 0) {
        return ATOM_C;
    }
    if (strcmp(buf, "O") == 0) {
        return ATOM_O;
    }
    if (strcmp(buf, "CB") == 0) {
        return ATOM_CB;
    }
    if (buf[0] == 'H' || buf[0] == 'D') {
        return ATOM_HYDROGEN;
    }
    if (buf[0] == 'C' || buf[0] == 'N' || buf[0] == 'O' || buf[0] == 'S') {
        return ATOM_SIDECHAIN;
    }
    return ATOM_OTHER;
}

/** Values of a dictionary column by role, or NULL when absent or not a dictionary. */
static const int32_t *role_values(const AtomTable *t, ColumnRole role)
{
    int i = cif_find_role(t, role);
    return i >= 0 && t->cols[i].kind == COL_DICT ? t->cols[i].values : NULL;
}

int sv_build(StructView *v, const AtomTable *t)
{
    memset(v, 0, sizeof(*v));
    int name_col = cif_find_role(t, ROLE_ATOM_NAME);
    if (name_col < 0 || t->cols[name_col].kind != COL_DICT) {
        return 0;
    }
    const Column *names = &t->cols[name_col];
    v->natoms = t->nrows;
    v->atom_name = names->values;
    v->alt = role_values(t, ROLE_ALT);
    v->nnames = names->ndict;
    v->name_class = rpz_malloc(names->ndict + 1U);
    for (uint32_t i = 0; i < names->ndict; i++) {
        v->name_class[i] = (uint8_t)classify_name(names->dict[i]);
    }

    int bcol = cif_find_role(t, ROLE_B);
    if (bcol >= 0 && t->cols[bcol].kind == COL_FIXED) {
        v->bfactor = t->cols[bcol].values;
        v->bfactor_scale = 1;
        for (int d = 0; d < t->cols[bcol].decimals; d++) {
            v->bfactor_scale *= 10;
        }
    }

    const int32_t *comp = role_values(t, ROLE_COMP);
    const int32_t *asym = role_values(t, ROLE_ASYM);
    const int32_t *seq = role_values(t, ROLE_SEQ);
    const int32_t *auth = role_values(t, ROLE_AUTH_SEQ);
    const int32_t *ins = role_values(t, ROLE_INS);
    const int32_t *model = role_values(t, ROLE_MODEL);

    size_t cap = 1024;
    v->res = rpz_malloc_array(cap, sizeof(Residue));
    v->res_of_atom = rpz_malloc_array(t->nrows, sizeof(uint32_t));
    uint32_t chain = 0;
    for (size_t i = 0; i < t->nrows; i++) {
        int same_chain = i > 0 && (asym == NULL || asym[i] == asym[i - 1]) &&
                         (model == NULL || model[i] == model[i - 1]);
        int same_group = same_chain && (seq == NULL || seq[i] == seq[i - 1]) &&
                         (auth == NULL || auth[i] == auth[i - 1]) &&
                         (ins == NULL || ins[i] == ins[i - 1]) &&
                         (comp == NULL || comp[i] == comp[i - 1]) &&
                         v->res[v->nres - 1U].natoms < MAX_GROUP_ATOMS;
        if (i > 0 && !same_chain) {
            chain++;
        }
        if (!same_group) {
            if (v->nres == cap) {
                cap *= 2U;
                v->res = rpz_realloc(v->res, cap * sizeof(Residue));
            }
            Residue *r = &v->res[v->nres++];
            r->first = (uint32_t)i;
            r->natoms = 0;
            r->comp = comp != NULL ? comp[i] : 0;
            r->chain = chain;
            for (int k = 0; k < 4; k++) {
                r->bb[k] = -1;
            }
        }
        Residue *r = &v->res[v->nres - 1U];
        r->natoms++;
        v->res_of_atom[i] = (uint32_t)(v->nres - 1U);
        unsigned cls = v->name_class[names->values[i]];
        if (cls <= ATOM_O && r->bb[cls] < 0) {
            r->bb[cls] = (int32_t)i;
        }
    }
    return 1;
}

void sv_free(StructView *v)
{
    free(v->res);
    free(v->name_class);
    free(v->res_of_atom);
    memset(v, 0, sizeof(*v));
}

uint32_t sv_map_atoms(const StructView *v, size_t r, size_t t, int32_t *map)
{
    const Residue *a = &v->res[r];
    const Residue *b = &v->res[t];
    uint32_t matched = 0;
    /* A small bitset marks template atoms already claimed; MAX_GROUP_ATOMS bounds
     * the size of every group. */
    uint64_t used[(MAX_GROUP_ATOMS + 63) / 64] = {0};
    for (uint32_t i = 0; i < a->natoms; i++) {
        uint32_t ai = a->first + i;
        int32_t name = v->atom_name[ai];
        int32_t best = -1;
        uint32_t best_j = 0;
        for (uint32_t j = 0; j < b->natoms; j++) {
            uint32_t bj = b->first + j;
            if (v->atom_name[bj] != name || ((used[j / 64U] >> (j % 64U)) & 1U) != 0) {
                continue;
            }
            if (best < 0) {
                best = (int32_t)bj;
                best_j = j;
            }
            if (v->alt == NULL || v->alt[bj] == v->alt[ai]) {
                best = (int32_t)bj;
                best_j = j;
                break;
            }
        }
        map[i] = best;
        if (best >= 0) {
            used[best_j / 64U] |= UINT64_C(1) << (best_j % 64U);
            matched++;
        }
    }
    return matched;
}
