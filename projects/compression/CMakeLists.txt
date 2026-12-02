add_libpgo_tools(runCompression "src/runCompression.cpp;src/plateGeometry.cpp;src/platePenaltyEnergy.cpp;src/compressionCheckpoint.cpp" "simulationRunner;projectCheckpoint")

if(TARGET Alembic::Alembic)
  add_libpgo_tools(exportCompressionABC "src/exportCompressionABC.cpp;src/compressionCheckpoint.cpp"
    "projectShellABC")
endif()

if(PGO_BUILD_TESTS)
  add_executable(compression_material_test test/compressionKoiterTest.cpp)
  target_link_libraries(compression_material_test PRIVATE simulationRunner compilation_flag GTest::gtest_main)
  target_compile_definitions(compression_material_test PRIVATE
    COMPRESSION_CASE="${CMAKE_CURRENT_SOURCE_DIR}/config/schwarz_p_2x1x1.json")
  add_test(NAME compression_material COMMAND compression_material_test)
  find_package(Python3 QUIET COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    if(TARGET exportCompressionABC)
      set(compression_exporter $<TARGET_FILE:exportCompressionABC>)
    endif()
    add_test(NAME compression_fixed_steps COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/test/test_compression.py" $<TARGET_FILE:runCompression>
      "${CMAKE_CURRENT_SOURCE_DIR}/config/schwarz_p_2x1x1.json" ${compression_exporter})
  endif()
endif()
