add_libpgo_tools(runLoad "src/runLoad.cpp;src/faceLoadDofs.cpp" "simulationRunner;projectCheckpoint")

if(TARGET projectShellABC)
  add_libpgo_tools(exportLoadABC "src/exportLoadABC.cpp" "projectShellABC")
endif()

if(PGO_BUILD_TESTS)
  find_package(Python3 QUIET COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    if(TARGET exportLoadABC)
      set(load_exporter $<TARGET_FILE:exportLoadABC>)
    endif()
    add_test(NAME load_static_equilibrium COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/test/test_load.py" $<TARGET_FILE:runLoad>
      "${CMAKE_CURRENT_SOURCE_DIR}/config/schwarz_p_20x3x20.json" ${load_exporter})
  endif()
endif()
