add_library(meshToolMain OBJECT meshToolMain.cpp)
target_link_libraries(meshToolMain PRIVATE compilation_flag PUBLIC configFileJSON)

function(add_mesh_tool target source deps)
  add_libpgo_tools(${target} "${source}" "${deps}")
  target_link_libraries(${target} PRIVATE meshToolMain)
endfunction()

add_subdirectory(runSim)
add_subdirectory(remeshSurface)
add_subdirectory(tetMesher)
add_subdirectory(animation)
add_subdirectory(cubicMesher)
