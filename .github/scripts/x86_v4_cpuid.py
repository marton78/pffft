"""Exit 0 if this x86-64 Windows CPU and OS run the variant x86_64_v4 of
src/variants/x86_64.cmake (AVX-512 F, DQ, CD, BW, VL and VBMI2, with the
AVX-512 registers saved by the OS), 1 if not, 2 if this is not 64-bit Windows
(or Python) or the check fails.

For the CI jobs (.github/scripts/x86-v4.sh) on Windows, where the shells'
/proc/cpuinfo does not list every flag: it runs CPUID and XGETBV itself, as
machine code in executable memory, independently of pffft's detection."""
import ctypes
import platform
import sys

if (sys.platform != "win32" or platform.machine().lower() not in ("amd64", "x86_64")
        or ctypes.sizeof(ctypes.c_void_p) != 8):
    sys.exit(2)

# void cpuid(uint32 leaf, uint32 subleaf, uint32 out[4]): Windows x64 ABI (rcx, rdx, r8)
CPUID = bytes([
    0x53,                    # push rbx
    0x89, 0xC8,              # mov eax, ecx
    0x89, 0xD1,              # mov ecx, edx
    0x0F, 0xA2,              # cpuid
    0x41, 0x89, 0x00,        # mov [r8], eax
    0x41, 0x89, 0x58, 0x04,  # mov [r8+4], ebx
    0x41, 0x89, 0x48, 0x08,  # mov [r8+8], ecx
    0x41, 0x89, 0x50, 0x0C,  # mov [r8+12], edx
    0x5B,                    # pop rbx
    0xC3,                    # ret
])
# uint64 xgetbv0(void)
XGETBV = bytes([
    0x31, 0xC9,              # xor ecx, ecx
    0x0F, 0x01, 0xD0,        # xgetbv
    0x48, 0xC1, 0xE2, 0x20,  # shl rdx, 32
    0x48, 0x09, 0xD0,        # or rax, rdx
    0xC3,                    # ret
])


def bit(v, n):
    return (v >> n) & 1


def runs_v4():
    kernel32 = ctypes.windll.kernel32
    kernel32.VirtualAlloc.restype = ctypes.c_void_p
    kernel32.VirtualAlloc.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_uint32, ctypes.c_uint32]
    mem = kernel32.VirtualAlloc(None, 4096, 0x3000, 0x40)  # MEM_COMMIT | MEM_RESERVE, PAGE_EXECUTE_READWRITE
    if not mem:
        return 2
    ctypes.memmove(mem, CPUID, len(CPUID))
    ctypes.memmove(mem + 64, XGETBV, len(XGETBV))
    Regs = ctypes.c_uint32 * 4
    cpuid_fn = ctypes.CFUNCTYPE(None, ctypes.c_uint32, ctypes.c_uint32, ctypes.POINTER(Regs))(mem)
    xgetbv_fn = ctypes.CFUNCTYPE(ctypes.c_uint64)(mem + 64)

    def cpuid(leaf, subleaf=0):
        r = Regs()
        cpuid_fn(leaf, subleaf, ctypes.byref(r))
        return list(r)  # eax, ebx, ecx, edx

    if cpuid(0)[0] < 7 or not bit(cpuid(1)[2], 27):  # leaf 7, OSXSAVE
        return 1
    # XCR0: SSE, AVX, opmask, the upper halves of zmm0-15 and zmm16-31
    if xgetbv_fn() & 0xE6 != 0xE6:
        return 1
    _, b, c, _ = cpuid(7, 0)
    need = [bit(b, 16), bit(b, 17), bit(b, 28), bit(b, 30), bit(b, 31), bit(c, 6)]  # F DQ CD BW VL, VBMI2
    return 0 if all(need) else 1


try:
    code = runs_v4()
except Exception:  # any failure: cannot tell
    code = 2
sys.exit(code)
