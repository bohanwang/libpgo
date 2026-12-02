set(AVAILABLE_LIBS)

foreach(lib ${PGO_GLOBAL_LIBRARY_TARGETS})
  if(TARGET ${lib})
    list(APPEND AVAILABLE_LIBS ${lib})
  endif()
endforeach()

add_mesh_tool(tetMesher tetMesher.cpp "${AVAILABLE_LIBS}")
target_link_libraries(tetMesher PRIVATE argparse::argparse)

add_mesh_tool(generateTetMeshSurfaceMesh generateTetMeshSurfaceMesh.cpp "${AVAILABLE_LIBS}")

if(TARGET Gmsh::Gmsh)
  add_mesh_tool(mshFileToVegFile mshFileToVegFile.cpp "${AVAILABLE_LIBS}")
endif()
