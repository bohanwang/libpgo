#include "compressionCheckpoint.h"

namespace pgo::Compression
{
nlohmann::json checkpointIdentity(const ConfigFileJSON &config)
{
  auto identity = Checkpoint::checkpointIdentity(config);
  auto &compression = identity.at("compression");
  const double s = compression.at("s");
  compression["delta-s"] = compression.value("delta-s", s > 0 ? s : 1.0);
  compression.erase("s");
  identity.erase("project-elastic-hessian");
  identity.erase("project-shell-hessian");
  return identity;
}

void normalizeSavedCase(nlohmann::json &savedCase)
{
  if (!savedCase.contains("compression")) {
    auto &compression = savedCase["compression"];
    for (const char *key : { "axis", "delta-s", "plate-stiffness" }) {
      compression[key] = savedCase.at(key);
      savedCase.erase(key);
    }
  }
  // Older project frames store physical plane-stress parameters. With explicit
  // IPC stiffness their converted native parameters describe the same case.
  if (savedCase.at("elastic-material") == "compression-koiter-stvk" && !savedCase.value("ipc-heuristic", false)) {
    const double E = savedCase.value("shell-youngs-modulus", 1e6);
    const double nu = savedCase.at("shell-poisson-ratio");
    const double nativeNu = nu / (1 + nu);
    const double bendingE = E * (1 + nativeNu) / (1 + nu);
    savedCase["elastic-material"] = "koiter-stvk";
    savedCase["shell-youngs-modulus"] = bendingE / 4;
    savedCase["shell-bending-youngs-modulus"] = bendingE;
    savedCase["shell-poisson-ratio"] = nativeNu;
    savedCase["shell-bending-poisson-ratio"] = nativeNu;
  }
}
}
