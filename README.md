RF Impedance Matching Networks (MATLAB)

Computes and verifies impedance matching solutions to match a complex load (ZL = 75 - j89 Ω) to a 50 Ω system at 3 GHz across three topologies:
- L-network: Numerical solution (fsolve) for series reactance and shunt susceptance (mapped to L and C).
- Single-stub shunt: Line length d and stub lengths (l) for both short-circuit and open-circuit stubs.
- Quarter-wave (λ/4) transformer + shunt: Shunt susceptance compensation, λ/4 characteristic impedance Zt, and equivalent stubs.
- Includes direct S11 checks and Smith chart / reflection coefficient plotting with a fallback when the RF Toolbox is unavailable.
