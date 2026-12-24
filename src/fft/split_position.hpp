namespace {
/* the size of a list of factors (decompose): the length, the number of factors,
   and at most 23 factors */
constexpr int IFAC_MAX_SIZE = 25;
} /* namespace */

/* The position of element K of a split transform of L levels whose levels
   below the top did not interleave (complex) or deinterleave (real) their
   blocks: with K = j_1 + p_1*(j_2 + p_2*(... + p_L*m)), it is
   j_1*M_1 + ... + j_L*M_L + m (elements of 2 vectors complex, 1 real), M_l
   the length of the blocks of level l. split_pos_next steps from K to K + 1. */
namespace {
typedef struct split_pos
{
  int    L, p[IFAC_MAX_SIZE], j[IFAC_MAX_SIZE];
  size_t M[IFAC_MAX_SIZE], off;
} split_pos;
} /* namespace */

[[maybe_unused]] static void split_pos_init(split_pos* s, int n, const int* ifac, int levels)
{
  int l;
  s->L   = levels;
  s->off = 0;
  for (l = 0; l < levels; ++l) {
    s->p[l]  = ifac[2 + l];
    s->j[l]  = 0;
    n       /= s->p[l];
    s->M[l]  = (size_t) n;
  }
}

[[maybe_unused]] static ALWAYS_INLINE(void) split_pos_next(split_pos* s)
{
  int l   = 0;
  s->off += s->M[0];
  while (++s->j[l] == s->p[l]) {
    s->j[l]  = 0;
    s->off  -= (size_t) s->p[l] * s->M[l];
    if (++l == s->L) {
      s->off += 1;
      return;
    }
    s->off += s->M[l];
  }
}
