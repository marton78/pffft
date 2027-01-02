/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief Macros that make names and strings from the values of other macros.

A plain `##` or `#` in a macro takes its arguments as they are written. These macros have a second
level, so that the preprocessor replaces the arguments first:

    PF_VCAT(a, b)      the name ab
    PF_VCAT3(a, b, c)  the name abc
    PF_VSTR(a)         the string "a"
*/

#ifndef PF_CONCAT_H
#define PF_CONCAT_H

#define PF_VCAT_(a, b) a##b
#define PF_VCAT(a, b) PF_VCAT_(a, b)
#define PF_VCAT3_(a, b, c) a##b##c
#define PF_VCAT3(a, b, c) PF_VCAT3_(a, b, c)
#define PF_VSTR_(a) #a
#define PF_VSTR(a) PF_VSTR_(a)

#endif /* PF_CONCAT_H */
