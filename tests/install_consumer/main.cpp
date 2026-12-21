// Calls the declared interface of an installed cellAdmix core: the version
// functions of the linked library against the version of the headers, and
// the Xenium feature classification. Exits with 0 when all checks pass.

#include <celladmix/interface.hpp>

#include <cstring>
#include <iostream>

int main() {
  int failures = 0;
  auto check = [&](bool ok, const char* what) {
    if (!ok) {
      std::cerr << "FAIL: " << what << "\n";
      ++failures;
    }
  };

  std::cout << "cellAdmix library version " << celladmix::version()
            << ", headers " << CELLADMIX_VERSION
            << ", interface " << celladmix::interface_version() << "\n";
  check(std::strcmp(celladmix::version(), CELLADMIX_VERSION) == 0,
        "library and header versions agree");
  check(std::strcmp(celladmix::kCelladmixVersion, CELLADMIX_VERSION) == 0,
        "kCelladmixVersion is CELLADMIX_VERSION");
  check(celladmix::interface_version() == CELLADMIX_INTERFACE_VERSION,
        "library and header interface versions agree");

  celladmix::XeniumLoadOptions options;
  check(celladmix::xenium_keeps_feature(options, "EPCAM"), "a gene enters the gene matrix");
  check(!celladmix::xenium_keeps_feature(options, "NegControlProbe_00001"),
        "a negative control probe does not");
  check(celladmix::xenium_parse_bool("True", false), "\"True\" reads as true");

  return failures == 0 ? 0 : 1;
}
