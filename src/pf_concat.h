/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/* Names and strings of parts that can be macros. The preprocessor replaces the arguments first:
     PF_VCAT(a, b)      the name ab
     PF_VCAT3(a, b, c)  the name abc
     PF_VSTR(a)         the string "a" */

#ifndef PF_CONCAT_H
#define PF_CONCAT_H

#define PF_VCAT_(a, b) a##b
#define PF_VCAT(a, b) PF_VCAT_(a, b)
#define PF_VCAT3_(a, b, c) a##b##c
#define PF_VCAT3(a, b, c) PF_VCAT3_(a, b, c)
#define PF_VSTR_(a) #a
#define PF_VSTR(a) PF_VSTR_(a)

#endif /* PF_CONCAT_H */
