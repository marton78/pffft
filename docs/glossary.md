# Glossary

The words that the comments in `src/` use with a special meaning. Each word has only this meaning
there. Within a section, each entry uses only words that were explained before it, or common
knowledge about FFTs. [architecture.md](architecture.md) says how the parts fit together.

- [Transforms](#transforms)
- [Vectors and layouts](#vectors-and-layouts)
- [Copies of the code](#copies-of-the-code)
- [Passes](#passes)
- [The steps around the passes](#the-steps-around-the-passes)
- [Long transforms](#long-transforms)
- [Memory and the CPU](#memory-and-the-cpu)
- [Signal processing in `src/dsp/`](#signal-processing-in-srcdsp)
- [Names of variables](#names-of-variables)

## Transforms

- **length, N**: the number of values that a transform takes: real numbers in a real transform,
  complex numbers in a complex one.
- **scalar**: a single floating-point number, float or double. A complex number is two scalars: the
  real part *re* and the imaginary part *im*.
- **forward, backward**: a forward transform computes the spectrum of a signal. A backward transform
  computes the signal from its spectrum.
- **sign of a transform**: the sign in the exponent of the Fourier sum, exp(±2πi·jk/N). It is −1 for
  the forward transform and +1 for the backward one.
- **canonical order, ordered**: the spectrum sorted by frequency. In a complex transform, this is
  F(0), F(1), ..., F(N−1). In a real one, it is F(0) to F(N/2−1), and the real number F(N/2) takes
  the place of the imaginary part of F(0), which is always zero.
- **F(0) and F(N/2), Nyquist term**: in the spectrum of a real transform, these two numbers are
  real. So they share the place of one complex number, and most code handles them separately. F(N/2)
  is the Nyquist term. It belongs to the highest frequency that N real numbers can represent.
- **internal order, unordered**: the order in which the vector code leaves a spectrum. Sorting costs
  time, and a convolution does not need it. The internal order depends on the number of lanes. For
  example, a complex transform of length 64 with four lanes starts with the real parts of F(0) to
  F(3), then their imaginary parts, then the same for F(16) to F(19).
- **reorder, zreorder**: to bring a spectrum from the internal order to the canonical one, or back.
- **in place**: the input and the output of a function are the same array.
- **work array**: an array for intermediate results, as large as the input. The caller of a
  transform gives it, or the library takes it from the stack.
- **setup**: the object that holds everything about a transform that does not depend on the data. A
  program makes a setup once per length and uses it for many transforms.
- **tuning, threshold**: a threshold is a size from which on, or up to which, a transform does
  something in another way, because that is faster there. Most thresholds count bytes. The tuning is
  the struct with all thresholds (`pffft_tuning_t`). The best values depend on the CPU
  ([tuning.md](tuning.md)).
- **the same bits**: two results are equal in every bit, not only nearly equal.
- **zero-phase filter**: a filter whose values are symmetric around the time 0. Its spectrum is
  real. A convolution with such a filter does not shift the signal in time.

## Vectors and layouts

- **vector, lane**: a vector is a fixed number of scalars that the CPU computes with at the same
  time. Each of these scalars is in one lane of the vector. A vector with four lanes holds four
  scalars.
- **shuffle**: an instruction that moves scalars to other lanes, in one vector or between two. It
  does not compute anything, so the code tries to need few of them.
- **transpose**: *v* vectors of *v* scalars are the rows of a square matrix. The transpose exchanges
  rows and columns: lane *j* of vector *i* goes to lane *i* of vector *j*. It consists of shuffles.
- **aligned**: an address is aligned to 16 bytes if it is a multiple of 16. Many instructions for
  vectors need aligned addresses, or are faster with them.
- **four lanes, eight lanes, one lane**: how a transform arranges its data. With *v* lanes, a
  transform of length N is *v* transforms of length N/*v*, which run side by side: lane *j* holds
  the values number *j*, *j* + *v*, *j* + 2*v* and so on. One lane is plain scalar code.
- **backend**: the operations of one SIMD instruction set for float or for double, as a struct in
  `src/simd/`. Examples are SSE, AVX and NEON.
- **layout, `L`**: a backend together with a number of lanes, as a C++ type (`src/fft/layout.hpp`).
  The code of the transforms consists of templates of the layout. Such a template takes its types
  from `L`. Constants of `L` say what the layout can do: `L::prefetch` is true if the layout has
  prefetches.
- **`Scalar`, `Vec`, `Reg`**: types of a layout. `Scalar` is float or double. `Vec` is a vector in
  memory, so all pointers into arrays are pointers to `Vec`. `Reg` is a vector in a local variable.
  In most layouts, `Vec` and `Reg` are the same type.
- **main layout, `MainLayout`**: the layout that can run every transform. It has four lanes. A build
  without SIMD instructions has four lanes too, or one lane, as the builder chooses. `main_lanes` is
  this number.
- **`EightLayout`**: the layout with eight lanes, which runs only some transforms. Only some builds
  have one. In the others, `EightLayout` is another name for `MainLayout`. `most_lanes` is its
  number of lanes: 8, or the same as `main_lanes`.
- **`buffer_align`, `stack_align`**: constants of a backend, in bytes. The arrays that a program
  gives to pffft must be aligned to `buffer_align`. The arrays that pffft puts on the stack are
  aligned to `stack_align`, which is less in some backends.
- **wide register, `L::has_wide`**: a 256-bit register that holds two vectors of four lanes. The
  data in memory still has four lanes. `L::has_wide` is true if a layout uses such registers,
  `L::Wide` has their operations, and `L::WideVec` is their type. A layout with eight lanes is
  something else.
- **register group, LMUL**: on RISC-V, one instruction can work on several consecutive registers at
  once. These registers are a register group, and LMUL is their number. For example, a vector of
  four doubles needs a group of two registers if a register has only 128 bits.

## Copies of the code

- **translation unit, object**: a translation unit is one source file with everything that it
  includes. The compiler makes one object file of it. If a program links a static library, the
  linker takes only the objects that the program needs.
- **copy**: the code of the transforms, compiled for one precision (float or double) and one set of
  SIMD instructions. A library has several copies of the same source. Each copy has its own names
  for its functions.
- **hidden symbol**: a function or variable that the parts of a library can use, but that a shared
  library does not show to programs.
- **runtime dispatch**: the library looks at the CPU while the program runs, and chooses the copy to
  use.
- **variant, baseline**: with runtime dispatch, each precision has several copies. Each of these is
  a variant. For example, one x86 library can have a variant for SSE and one for AVX2. The baseline
  is the variant that runs on every CPU that the library supports.
- **requirements** of a variant: the features that a CPU must have to run the variant, such as AVX2,
  as the bits of an int (`src/cpu_features/`).

## Passes

An FFT whose length n is a product of factors is a sequence of passes, one per factor. The examples
below are the passes of n = 4·3·8 = 96.

- **pass, radix**: a pass reads the whole array once and writes another one. The pass for the factor
  *p* has radix *p*. It combines *p* values at a time.
- **element**: the unit in which a pass counts. In a real transform an element is one vector. In a
  complex transform it is two vectors: the real parts, then the imaginary parts.
- **`l1`, `ido`**: `l1` is the product of the factors before the factor of a pass, `ido` the product
  of the factors after it. In the example, the pass of radix 3 has `l1` = 4 and `ido` = 8. Both
  names come from FFTPACK, the library that pffft is based on. Careful: here `ido` counts elements.
  In the kernels of the complex passes it counts vectors, so it is twice as large there.
  In a split transform (see "Long transforms"), the plan has other values of `l1`: a pass gets only
  one block at a time, and `l1` counts inside this block. It is 1 for the pass of each level. For a
  pass of the leaf blocks, it is the product of the factors between the last level and this pass.
  `ido` is the same with and without a split.
- **row**: `ido` elements next to each other in memory (in the kernels: `ido` vectors). The input of
  a pass has *p·l1* rows, and so has the output. The pass of radix 3 in the example has 12 rows of 8
  elements.
- **block, leg**: the two ways to group the rows. One side of a pass, the input or the output, has
  `l1` blocks. A block is *p* rows next to each other. The other side has *p* legs. A leg is `l1`
  rows next to each other. The pass computes row *k* of all legs from the rows of block *k*, or the
  other way round. In the example, the pass of radix 3 has 4 blocks of 3 rows on one side, and 3
  legs of 4 rows on the other. `src/fft/passes/butterflies.hpp` has a picture. The word *block* has
  other meanings too, see "leaf block" and "block of a step".
- **butterfly**: the small Fourier transform of *p* values that a pass repeats for all elements. One
  butterfly takes one element of each of the *p* rows of a block and writes one element of each of
  the *p* legs, or the other way round.
- **pair, mirrored pair**: only in the passes of real transforms. A pair is the elements *i*−1 and
  *i* of a row, the real and the imaginary parts of one complex number per lane. The mirrored pair
  has the same distance from the other end of the row: the elements *ido*−*i*−1 and *ido*−*i*. For
  two scalars next to each other, see "pair of scalars".
- **last element of an even row**: in the passes of real transforms, a row with an even *ido* has a
  last element that is in no pair, like the first one. The passes compute it with formulas of its
  own.
- **twiddle**: a complex number of absolute value 1, exp(iφ). A pass multiplies the values of the
  legs 1, 2, ... by twiddles. The setup computes all twiddles once. A twiddle is stored as two
  scalars, cos φ and sin φ, and applies to all lanes.
- **decimation in time, in frequency**: two ways to divide an FFT into passes. A pass of decimation
  in time multiplies by twiddles first and then does the butterflies. It reads legs and writes
  blocks. A pass of decimation in frequency does the butterflies first. It reads blocks and writes
  legs. The passes of the forward real transform are of the first kind, all others of the second
  kind.
- **Good-Thomas**: a way to compute a Fourier transform of length *a·b* from shorter ones of the
  lengths *a* and *b*, without twiddles between them. *a* and *b* must have no common factor. The
  butterfly of radix 6 is made of radix 2 and 3 in this way.
- **kernel**: a compiled function with the loop of a pass. A pass can have several kernels, which
  compute the same bits in different ways. "The kernels" also means their source,
  `src/fft/passes/radix_*.hpp`.
- **body**: the loop of a pass as a function that is always inlined. A kernel is a function that is
  not inlined, and has the code of a body inside. Several kernels can share one body.
- **flag**: one bit of an int that asks a pass for a certain kind of kernel. For example,
  `PASS_PREFETCH` asks for the kernel that prefetches (`src/fft/passes/pass_policy.hpp`).
- **[re | im]**: a wide register that holds one complex element: the vector of real parts in its
  lower half, the vector of imaginary parts in its upper half.
- **row kernel**: a kernel of radix 4 with twiddles that holds two rows of four lanes in one wide
  register. The flag `PASS_TWO_ROWS` asks for it. Only a library with `PFFFT_ALL_KERNELS` has row
  kernels.
- **plan**: the list of the passes in a setup. For each pass it has the radix, `l1`, `ido`, the
  twiddles and the flags.
- **driver**: a function that runs the passes of a transform one after the other and chooses the
  array that each pass reads and writes.
- **route**: the part of a setup that says which driver runs the transform, and in which array the
  driver starts, so that the last step writes the output.
- **short transform**: one of the shortest lengths, which has a function of its own instead of a
  loop over the passes. It gives the same bits, and needs no work array.

## The steps around the passes

- **interleaved**: the real and the imaginary parts alternate, re im re im. The arrays of the caller
  have complex numbers in this form. The passes need them separated: one vector of real parts, then
  one of imaginary parts. To uninterleave is to separate the real and the imaginary parts of the
  input into vectors. To interleave is the reverse, for the output of a backward transform.
- **`L::interleaved_access`**: true if the backend can load and store two vectors as interleaved
  complex numbers with functions of its own, `load_interleaved()` and `store_interleaved()`. So far,
  this is only the backend for RISC-V with eight lanes. The other backends interleave with shuffles.
- **pair of scalars**: two scalars next to each other in memory, in most cases the two parts of an
  interleaved complex number. The comments always say "of scalars", because a "pair" alone is
  something else.
- **FFTPACK order**: the order in which the passes of a real transform of length *n* leave the
  spectrum: re f(0), re f(1), im f(1), re f(2), im f(2) and so on. If *n* is even, the last value is
  f(*n*/2), which is real. Each lane has a spectrum of its own in this order.
- **finalize**: the step after the passes of a forward transform. The passes compute one transform
  per lane, and finalize combines the lanes into one spectrum.
- **twiddles between the lanes, `e`**: finalize multiplies the values of the lanes 1, 2, ... by
  these twiddles before it combines the lanes. They are not the twiddles of the passes, which are
  the same for all lanes.
- **preprocess**: the reverse of finalize. This step comes before the passes of a backward
  transform.
- **block of a step**: *v*·*v* complex numbers, with *v* lanes. Finalize, preprocess and reorder
  work on one such block at a time. So the length of a transform must be a multiple of the block.
  In the internal order of a complex transform, block *k* consists of *v* pairs of vectors. Pair *s*
  has the numbers F(*v*·(*k* + *s*·*blocks*) + *j*) in the lanes *j* = 0 ... *v*−1, where *blocks*
  is the number of blocks. In units of *v* complex numbers, the pair is at place *v*·*k* + *s* in
  the internal order, and at place *k* + *s*·*blocks* in the canonical order. For real transforms,
  `src/fft/steps/steps_real.hpp` has tables.
- **part of a spectrum**: the canonical order, cut into *v* equal pieces, with *v* lanes. In the
  internal order, a part has the same two vectors of every block: a vector of real parts and one of
  imaginary parts. For a loop over the blocks, each part of the canonical order is one stream (see
  "Memory and the CPU").
- **number and place in a part**: the numbers of a part are counted in the internal order: number
  *j* is in lane *j* % *v* of block *j* / *v*. The places are counted in the canonical order: place
  0 is the first complex number of the part.
- **part that goes up, part that goes down**: in a part that goes up, number *j* is at place *j*.
  Only real transforms have parts that go down. There, number 0 is at place 0, and every other
  number *j* is at place *h*−*j*, where *h* is the length of the part. So the numbers 0 1 2 3 4 5 6
  7 become 0 7 6 5 4 3 2 1.
- **cursor**: an object that gives a loop the elements 0, 1, 2 and so on of a transform, also if
  they do not follow each other in memory. `get()` returns the address of the current element,
  `advance()` goes to the next one.
- **sweep**: one run through the whole array, from its start to its end. A pass is a sweep, and so
  is finalize. If the array is larger than the cache, each sweep has to load all of the array from
  memory.
- **fused**: two steps that the code does in one sweep, to save the other sweep. For example, an
  ordered forward transform reorders each block of the step right after finalize. (For "fused"
  products and sums, see "contraction".)
- **chunk**: only in `src/fft/split_top.hpp`. The first pass of a complex transform has *p* input
  rows. A chunk is the part of a row that preprocess computes at a time, before the fused pass reads
  it.

## Long transforms

- **split**: a transform whose arrays do not fit in the cache is split into blocks. The blocks are
  transformed one after the other, each while it is in the cache.
- **interleave, deinterleave blocks**: to interleave *p* blocks is to merge them: block *j* gives
  the elements *j*, *j*+*p*, *j*+2*p* and so on. To deinterleave is the reverse: it sorts the
  elements into the blocks. This moves whole elements. It has nothing to do with real and imaginary
  parts.
- **level**: a block that is still too large is split again. Each such division is one level.
- **leaf block**: a block that is not split any further.
- **final order**: the order that the elements have in the array when the transform is not split. In
  the leaf blocks, they stand in another order.
- **composed**: a split transform is composed if one sweep brings the elements into the leaf blocks
  of all levels, or takes them out of there. The other way is one sweep for each level.
- **group**: only in composed real transforms. The leaf blocks that a sweep visits one after the
  other at a constant distance are a group. A group has as many leaf blocks as the radix of the
  first level.

## Memory and the CPU

- **cache line, line**: the 64 bytes that the CPU moves between the memory and its caches at a time.
- **stream**: a run of addresses, one after the other, that a loop reads or writes. A pass of radix
  4 has four output streams, one for each leg (or for each row of a block).
- **whole lines**: a loop that has several output streams usually writes a part of a line to each of
  them in turn. Many CPUs load a line from memory before they write a part of it. If the loop writes
  the 64 bytes of a line one directly after the other, the CPU can skip this load.
- **set, way**: a cache cannot put a line at any place. The address of a line decides to which set
  of the cache the line belongs, and a set has room for only a few lines. These places are its ways:
  an L1 cache often has 8. Lines whose addresses differ by a multiple of a certain power of two,
  often 4096 bytes in an L1 cache, belong to the same set. So if a loop has more streams at such a
  distance than there are ways, the streams remove each other's lines from the cache.
- **write streaming**: some CPUs notice that a loop writes many whole lines one after the other.
  They then write the lines to memory and do not keep them in their caches. That is bad if the next
  step reads these lines.
- **store forwarding**: a store waits in a queue before its data are in the cache. A load of the
  same data can take them from the queue. If a load needs the data of two stores, most CPUs cannot
  do this. Then the load waits until both stores are in the cache.
- **prefetch**: an instruction that asks the CPU to load a line into the cache before the program
  needs it.
- **contraction**: the compiler turns a product and a sum, a·b + c, into one instruction (FMA),
  which rounds once instead of twice. This changes the last bits of the result. pffft allows
  contraction only within one C++ expression ([accuracy.md](accuracy.md#contraction)). So two loops
  with the same expressions give the same bits.
- **spill**: if a loop needs more registers than the CPU has, the compiler keeps some values on the
  stack, and loads them again when they are needed. This takes time.
- **ulp**: the distance between two neighbouring floating-point numbers. An error of one ulp is an
  error in the last bit.

## Signal processing in `src/dsp/`

- **sample, sample rate, fs**: a signal is a sequence of samples, which are real or complex numbers.
  The sample rate fs is the number of samples per second. Frequencies are often given relative to
  it: at the frequency fs/4, one period takes four samples.
- **phase, phase increment**: the phase is the angle of an oscillation at a sample. The phase
  increment is the difference between the angles of two neighbouring samples.
- **phasor**: a complex number of absolute value 1, exp(iφ), where φ is the phase.
- **carrier**: a signal of a single frequency, that is, a sequence of phasors with a constant phase
  increment.
- **mixer**: multiplies a signal by a carrier. This shifts all frequencies of the signal by the
  frequency of the carrier.
- **reducing the sample rate by a factor D**: only one output sample for D input samples. In signal
  processing this is called decimation. The comments do not use this word alone, because it has
  another meaning for passes.
- **CIC filter, integrator, comb**: a filter (cascaded integrator-comb) that reduces the sample rate
  with additions and subtractions only. An integrator adds each input sample to a sum. A comb
  subtracts the previous sample from each sample. The integrators run at the sample rate of the
  input, the combs at that of the output.

## Names of variables

| Name | Meaning |
|---|---|
| `Ncvec` | the number of complex vectors (pairs of a real and an imaginary vector) in the array of a transform |
| `ip` | the radix of a pass |
| `leg_size` | `l1`·`ido`, the vectors in a leg |
| `flags` | the flags of a pass |
| `direction`, `D` | the direction of a transform, forward or backward, of type `Direction`: as a value, and as a template parameter |
| `sign` | the sign of the transform, −1 or +1 |
| `wa` | the twiddles of a pass |
| `e` | the twiddles between the lanes, for finalize and preprocess |
| `cc`, `ch` | the input and the output of a kernel. These names come from FFTPACK, as do `l1`, `ido` and `wa` |
| `in`, `out`, `work` | whole arrays of a transform |
| `S` | the number of scalars in the array of a transform: N for a real transform, 2N for a complex one |
