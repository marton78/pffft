/* the fixture of check_exports: a library built without the hidden
   visibility preset exports a name that its header does not declare */
#include "fixture_exports.h"

int pffft_fixture_undeclared(int n) { return n + 1; }

int pffft_fixture_exported(int n) { return pffft_fixture_undeclared(n) * 2; }
