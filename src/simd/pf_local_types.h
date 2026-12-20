/* PF_LOCAL_TYPES_BEGIN, PF_LOCAL_TYPES_END: around the types that a
   backend defines (the vector types that are structs, v4sf_union), and the
   private types of pffft_priv_impl.h. Every copy of pffft in a build
   defines them its own way, with its precision, lanes and flags. Compiled
   as C++, pffft_precision_impl.h makes them an unnamed namespace, so that
   each copy's types are its own (the one definition rule). Elsewhere, and
   in C, they are nothing. */
#ifndef PF_LOCAL_TYPES_H
#define PF_LOCAL_TYPES_H

#ifndef PF_LOCAL_TYPES_BEGIN
#  define PF_LOCAL_TYPES_BEGIN
#  define PF_LOCAL_TYPES_END
#endif

/* PF_LITERAL(T){ ... }: a value of the struct or vector type T, a compound
   literal in C, a list initialisation in C++ (which has no compound
   literals; GCC and Clang warn of theirs). The same code with Clang. */
#ifdef __cplusplus
#  define PF_LITERAL(T) T
#else
#  define PF_LITERAL(T) (T)
#endif

#endif
