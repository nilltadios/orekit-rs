# Optimal control in other frames

Started at 51c4381. The quick build passed ControlParity (25 comparisons) and ThreeBodyParity (8), both bit-identical. The 233 Rust tests passed.
The inventory is in PORTING.md. The next step is the rates and the Hamiltonian at one state, including absolute coordinates.
Single shooting in turning frames depends on the propagation work on main. Multiple shooting and the Field interfaces are outside this change.
