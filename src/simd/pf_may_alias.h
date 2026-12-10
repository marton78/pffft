/* PF_MAY_ALIAS: GCC's and Clang's may_alias attribute, for the vector
   types of the backends that are structs (the four-lane scalar code, and
   double precision with SSE2, NEON and WebAssembly SIMD) and their
   v4sf_union.

   pffft reads and writes its callers' buffers through pointers to v4sf and
   v4sf_union. Where these are structs, C's aliasing rules let a compiler
   assume that such an access touches no object of another struct type,
   such as a caller's struct holding the buffer. Where GCC compiled pffft
   together with the caller (a unity build, LTO), it removed the caller's
   writes to an input as dead stores and read an output's old values after
   the call. may_alias makes the accesses alias every type, as a char does.
   The backends built on the compilers' own vector types need nothing: those
   alias their element type. MSVC has no type-based alias analysis. */
#ifndef PF_MAY_ALIAS_H
#define PF_MAY_ALIAS_H

/* a compiler that defines __GNUC__ but lacks the attribute can be given
   -DPF_MAY_ALIAS= */
#ifndef PF_MAY_ALIAS
#  if defined(__GNUC__) || defined(__clang__)
#    define PF_MAY_ALIAS __attribute__((__may_alias__))
#  else
#    define PF_MAY_ALIAS
#  endif
#endif

#endif
