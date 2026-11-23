# Create programs.
add_executable(pm_ptest ptest.c io.c adaptgraph.c)
add_executable(pm_mtest mtest.c io.c)
add_executable(pm_parmetis parmetis.c io.c adaptgraph.c)
add_executable(pm_pometis pometis.c io.c)
add_executable(pm_dglpart dglpart.c)

set(parmetis_apps pm_ptest pm_mtest pm_parmetis pm_pometis pm_dglpart)

# Link with the required libraries
foreach(prog IN LISTS parmetis_apps)
  target_include_directories(${prog} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(${prog} PRIVATE parmetis METIS::METIS GKlib::GKlib MPI::MPI_C
  $<$<BOOL:${UNIX}>:m>)

  add_test(NAME ${prog} COMMAND ${prog})
endforeach()

if(WIN32 AND BUILD_SHARED_LIBS)
  set_tests_properties(${parmetis_apps} PROPERTIES ENVIRONMENT_MODIFICATION
    "PATH=path_list_prepend:$<TARGET_FILE_DIR:PARMETIS::PARMETIS>;PATH=path_list_prepend:$<TARGET_FILE_DIR:METIS::METIS>;PATH=path_list_prepend:$<TARGET_FILE_DIR:GKlib::GKlib>")
endif()

install(TARGETS ${parmetis_apps})
