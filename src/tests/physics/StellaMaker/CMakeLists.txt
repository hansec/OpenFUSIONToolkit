# StellaMaker Python API tests
configure_file( stellamaker_testing.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( test_StellaMaker_W7X.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( test_StellaMaker_li383.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( test_StellaMaker_freeb.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )

# Reuse small meshes and profile/coil fixtures from the StellaMaker examples
configure_file( ../../../examples/StellaMaker/MRX_benchmark/w7x_eim_b10_hex_h1_720.h5 ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( ../../../examples/StellaMaker/MRX_benchmark/li383_hex_912_curved.h5 ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( ../../../examples/StellaMaker/MRX_benchmark/li383_p_prof.dat ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( ../../../examples/StellaMaker/MRX_benchmark/li383_lam_prof.dat ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( ../../../examples/StellaMaker/W7X/w7x_eim_freeb_hex.h5 ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( ../../../examples/StellaMaker/W7X/coils_w7x_eim.dat ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
