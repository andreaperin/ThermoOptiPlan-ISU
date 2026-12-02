# Performance functions of a doublet, computed from the well time series of one OGS run
# (see well_series_fast in extractor.jl): times t [s], production temperature T_prod [°C],
# mean pressure on the production and injection well lines p_prod, p_inj [Pa].

using Statistics

const SECONDS_PER_YEAR = 365 * 24 * 60 * 60
const J_PER_GWH = 3.6e12

"""
    Doublet(; ρ_w, c_w, T_inj, Q, symmetry=2, η_pump=0.7)

Fixed data of the doublet for the energy balance. `Q` is the volumetric rate simulated by OGS [m³/s]
(Line source term [m³/(s·m)] × well-line length: the HT pressure equation is volumetric).
`symmetry` scales the simulated half domain (symmetry plane through the wells, y = 0) to the full doublet.
`η_pump` is the pump efficiency (hydraulic → electric power), an assumption.
"""
Base.@kwdef struct Doublet
    ρ_w::Float64        # brine density [kg/m³]
    c_w::Float64        # brine specific heat capacity [J/(kg·K)]
    T_inj::Float64      # injection temperature [°C]
    Q::Float64          # simulated volumetric rate [m³/s]
    symmetry::Float64 = 2.0
    η_pump::Float64 = 0.7
end

# trapezoidal rule (the output times are not equally spaced)
trapezoid(t, f) = sum((t[i+1] - t[i]) * (f[i] + f[i+1]) / 2 for i in 1:(length(t)-1))

"""
    crossing_year(t, T; ΔT=1)

Time [years] at which T first drops ΔT below its initial value, by linear interpolation between
output times; the end of the series if it never does.
"""
function crossing_year(t::AbstractVector, T::AbstractVector; ΔT::Real=1)
    target = T[1] - ΔT
    i = findfirst(<=(target), T)
    (i === nothing || i == 1) && return t[end] / SECONDS_PER_YEAR
    t1, t2, T1, T2 = t[i-1], t[i], T[i-1], T[i]
    return (t1 + (target - T1) * (t2 - t1) / (T2 - T1)) / SECONDS_PER_YEAR
end

"""
    energy_balance(t, T_prod, p_prod, p_inj, d::Doublet)

Thermal energy produced, pump energy needed and net energy gain of the full doublet over the run [GWh]:

    E_th   = ∫ ρ_w c_w Q (T_prod − T_inj) dt
    E_pump = ∫ Q (p_inj − p_prod) / η_pump dt      (pressure difference across the reservoir only)
    E_net  = E_th − E_pump
"""
function energy_balance(t, T_prod, p_prod, p_inj, d::Doublet)
    Q = d.Q * d.symmetry
    P_th = d.ρ_w * d.c_w * Q .* (T_prod .- d.T_inj)
    P_pump = Q .* (p_inj .- p_prod) ./ d.η_pump
    E_th = trapezoid(t, P_th) / J_PER_GWH
    E_pump = trapezoid(t, P_pump) / J_PER_GWH
    return (thermal=E_th, pump=E_pump, net=E_th - E_pump)
end

net_energy_gain(t, T_prod, p_prod, p_inj, d::Doublet) = energy_balance(t, T_prod, p_prod, p_inj, d).net
