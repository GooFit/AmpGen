#define BOOST_TEST_DYN_LINK

#define BOOST_TEST_MODULE "PhaseSpace"

#include <boost/test/unit_test.hpp>
#include <boost/preprocessor/comparison/not_equal.hpp>
#include <boost/preprocessor/control/iif.hpp>
#include <boost/preprocessor/logical/compl.hpp>
#include <boost/test/tools/context.hpp>
#include <boost/test/tools/detail/tolerance_manip.hpp>
#include <boost/test/tools/interface.hpp>
#include <boost/test/unit_test_suite.hpp>
#include <string>
#include <vector>

#include "AmpGen/PhaseSpace.h"
#include "AmpGen/Random.h"
#include "AmpGen/Event.h"
#include "AmpGen/EventType.h"

namespace tt = boost::test_tools;
using namespace AmpGen;

BOOST_AUTO_TEST_CASE(phaseSpace_threeBody) {
  AmpGen::PhaseSpace phsp(AmpGen::EventType({"Xi(c)+", "Lambda0", "K0", "pi+"}), new Random(15));

#if USE_ROOT
  // reference values for the TRandom3-based Random
  std::vector<double> test_event
    = {-0.235918, -0.242689, 0.278177, 1.19862, -0.300608, -0.0584944, -0.0117436, 0.584418, 0.536526, 0.301183, -0.266434, 0.684864};
#else
  // reference values for the std::mt19937-based Random
  std::vector<double> test_event = {0.045718283604603012, -0.23993967767396432, 0.7866834270819052, 1.3868239186401308, -0.11777331265455007, 0.16698989012488399,
                                   -0.71226241773199617, 0.89257695538646731, 0.072055029049947081, 0.072949787549080297, -0.074421009349908973, 0.18849912597340154};
#endif

  auto new_event = phsp.makeEvent();
  //  auto new_event = phsp.generate();

  for(int i = 0; i < 12; ++i) BOOST_TEST(test_event[i] == new_event[i], boost::test_tools::tolerance(1e-5));
}
