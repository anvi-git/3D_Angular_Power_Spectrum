"""
    setup_cosmology_grid(; cosmo, N, Nk, Nkp, Nkpp, n_cheb) -> NamedTuple

Load the background cosmology data and build the distance, redshift,
multipole, and wavenumber grids used by a run.

Keyword arguments configure the cosmological model and grid sizes.
Returns a named tuple containing the loaded data, interpolations, grids,
and their bounds.
"""
function setup_cosmology_grid(;
    cosmo  = bb.FlatΛCDM(),
    N      = 2^15 + 1,
    Nk     = 150,
    Nkp    = 150,
    Nkpp   = 150,
    n_cheb = 100
)
    # background quantities
    data_dir = normpath(joinpath(@__DIR__, "..", "data", "background"))
    z_b      = npzread(joinpath(data_dir, "z.npy"))
    x_b      = npzread(joinpath(data_dir, "chi.npy"))
    n5k_bins = npzread(joinpath(data_dir, "dNdzs_fullwidth.npz"))
    
    # Akima interpolations
    z_of_χ   = DataInterpolations.AkimaInterpolation(z_b, x_b)
    chi_of_z = DataInterpolations.AkimaInterpolation(x_b, z_b)
    
    # grids in x and z
    xmin = 26
    xmax = 7000
    x    = LinRange(xmin, xmax, N)
    z    = z_of_χ.(x)
    
    zmin = minimum(z)
    zmax = maximum(z)
    
    # harmonic space and boundaries of the wavenumbers
    ℓ    = LinRange(2, 200, 100)
    kmax = 200 / 13 # 
    kmin = 2.5 / xmax
    
    return (
        cosmo=cosmo, N=N, Nk=Nk, Nkp=Nkp, Nkpp=Nkpp, n_cheb=n_cheb,
        z_b=z_b, x_b=x_b, n5k_bins=n5k_bins,
        z_of_χ=z_of_χ, chi_of_z=chi_of_z,
        xmin=xmin, xmax=xmax, x=x, z=z, zmin=zmin, zmax=zmax,
        ℓ=ℓ, kmax=kmax, kmin=kmin
    )
end

