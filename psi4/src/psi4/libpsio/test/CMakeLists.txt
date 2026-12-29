# Standalone tests for libpsio: a round-trip exerciser and one for PSIO::reserve.
# Each links the libpsio/libpsi4util/liboptions/libciomr static archives plus a
# tiny stubs TU (test/stubs.cc) for the runtime globals normally provided by
# core.cc, so the tests are self-contained (no python, no libdpd).
#
# Only the executables are defined here. See ctest registration in `tests/libpsio/`
# (an add_test() in this scope would not register at all: psi4-core is a separate
# ExternalProject that never calls enable_testing()).
add_executable(psio_roundtrip_test.x psio_roundtrip_test.cc stubs.cc)
target_link_libraries(psio_roundtrip_test.x PRIVATE psio psi4util options ciomr)

add_executable(psio_reserve_test.x psio_reserve_test.cc stubs.cc)
target_link_libraries(psio_reserve_test.x PRIVATE psio psi4util options ciomr)
