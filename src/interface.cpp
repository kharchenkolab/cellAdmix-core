// Version functions of the declared interface (interface.hpp).

#include "celladmix/interface.hpp"

namespace celladmix {

const char* version() { return CELLADMIX_VERSION; }

int interface_version() { return CELLADMIX_INTERFACE_VERSION; }

}  // namespace celladmix
