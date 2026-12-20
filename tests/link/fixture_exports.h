/* the fixture of check_exports: its header declares one export */
#if defined(__GNUC__) || defined(__clang__)
#  define FIXTURE_EXPORT __attribute__((visibility("default")))
#else
#  define FIXTURE_EXPORT
#endif
FIXTURE_EXPORT int pffft_fixture_exported(int n);
