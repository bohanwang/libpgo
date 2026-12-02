#include "configFileJSON.h"
#include "deformationModelEnergy.h"
#include "deformationModelManager.h"
#include "initPredicates.h"
#include "runIPCSimSetup.h"
#include <gtest/gtest.h>

namespace
{
using namespace pgo;
namespace ES = EigenSupport;

TEST(CompressionMaterial, SchwarzPAssemblyMatchesLitepgo)
{
  ConfigFileJSON config(COMPRESSION_CASE);
  config.handle()["project-elastic-hessian"] = false;
  Mesh::initPredicates();
  auto context = RunIPCSim::buildShellIpcSimulation(config);
  ASSERT_EQ(context.deformationModelManagerOwner->getNumElasticParameters(), 5);
  const auto &X = context.simulationRestPosition;
  ASSERT_EQ(X.size(), 3 * 4243);
  ES::VXd d(X.size());
  for (int i = 0; i < X.size(); i += 3) {
    const double x = X[i], y = X[i + 1], z = X[i + 2];
    d.segment<3>(i) << .02 * x * z, .03 * x * y, -.04 * z + .01 * x * x;
  }
  const ES::VXd u = .1 * d;
  ES::VXd grad(X.size());
  ES::SpMatD H;
  const auto &shell = *context.elasticEnergy;
  shell.gradient(u, grad);
  shell.createHessian(H);
  shell.hessian(u, H);
  // fit_micro.compression.model.shell_components on the same OBJ and field.
  EXPECT_NEAR(shell.func(u), 2.1717109243679293, 1e-10);
  EXPECT_NEAR(grad.dot(d), 43.418676798844174, 1e-9);
  EXPECT_NEAR(d.dot(H * d), 433.7264727633418, 1e-8);
}
}  // namespace
