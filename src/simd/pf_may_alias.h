/* PF_MAY_ALIAS: GCC's and Clang's may_alias attribute, for the vector
   types of the backends that are structs (the four-lane scalar code, and
   double precision with SSE2, NEON and WebAssembly SIMD) and for every
   backend's v4sf_union.

   pffft reads and writes its callers' buffers through pointers to v4sf
   and, for single lanes, to v4sf_union. Where these are structs or unions,
   C's and C++'s aliasing rules let a compiler assume that such an access
   touches no object of another aggregate type, such as a caller's struct
   holding the buffer or an array of std::complex<float>, float _Complex or
   {re, im} structs. Where GCC compiled pffft together with the caller (a
   unity build, LTO), it removed the caller's writes to an input as dead
   stores and read an output's old values after the call; through a lane
   of the union it does so even across a call it does not inline, from
   what it records of the callee's stores. may_alias makes the accesses
   alias every type, as a char does. The vector types of the compilers
   themselves alias their element type: for whole vectors the backends
   built on them need nothing. */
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
