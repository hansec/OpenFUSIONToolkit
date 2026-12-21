install(FILES oft.in DESTINATION examples/MUG/NCSX_heating COMPONENT examples)
configure_file( oft.in ${CMAKE_CURRENT_BINARY_DIR} COPYONLY)
install(FILES oft_in.xml DESTINATION examples/MUG/NCSX_heating COMPONENT examples)
configure_file( oft_in.xml ${CMAKE_CURRENT_BINARY_DIR} COPYONLY)
# Use the mesh from the Marklin NCSX example
install(FILES ../../Marklin/NCSX/NCSX_period.h5 DESTINATION examples/MUG/NCSX_heating COMPONENT examples)
configure_file( ../../Marklin/NCSX/NCSX_period.h5 ${CMAKE_CURRENT_BINARY_DIR} COPYONLY)
oft_add_exe( MUG_ncsx_heat.F90 )
