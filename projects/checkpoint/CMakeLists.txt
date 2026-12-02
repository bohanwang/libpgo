add_library(projectCheckpoint STATIC projectCheckpoint.cpp)
target_include_directories(projectCheckpoint PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(projectCheckpoint PUBLIC configFileJSON eigenSupport PRIVATE compilation_flag)

if(TARGET Alembic::Alembic)
  add_library(projectShellABC STATIC exportShellABC.cpp)
  target_link_libraries(projectShellABC PUBLIC projectCheckpoint PRIVATE Alembic::Alembic mesh compilation_flag)
endif()
