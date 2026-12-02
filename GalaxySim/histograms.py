from check_lookup_tables import *
import matplotlib.pyplot as plt

tables = inspect_lookup_tables()

# plot_invalid_R_histogram(
#     tables["j"],
#     bins=100,
#     output_file="J_invalid_R.png",
# )

# plot_invalid_Z_histogram(
#     tables["j"],
#     bins=100,
#     output_file="J_invalid_Z.png",
# )

# plt.show()


hydro_table = tables["hydro"]
thermo_table = tables["thermo"]
J_table = tables["j"]
R = thermo_table.R
dphi_dr = thermo_table.fields["dphi_dR"]
dT_inv_dz = thermo_table.fields["dTinv_dz"]
dphi_dz = thermo_table.fields["dphi_dz"]
dT_inv_dR = thermo_table.fields["dTinv_dR"]
z = thermo_table.Z

term_1 = dphi_dr*dT_inv_dz
term_2 = dphi_dz*dT_inv_dR

integrand = term_1-term_2

min_z_ind = np.argmin(np.abs(z))
min_R_ind = np.argmin(np.abs(R))

# print(T[:,320])

solar_mass_g = 1.98847e33
kpc_cm = 3.0856775814913673e21
proton_mass_g = 1.67262192369e-24
mu = 0.6

# print(np.where(integrand[min_R_ind, :] != 0))

# plt.loglog(R, -term_1[:, min_z_ind], 'o')
# plt.loglog(R, -term_2[:, min_z_ind], 'o')
plt.semilogx(np.abs(z), integrand[min_R_ind, :], 'o')

# plt.loglog(R, T[:, min_z_ind] * solar_mass_g / kpc_cm**3 / (mu * proton_mass_g), 'o')
# plt.loglog(z, T[min_R_ind, :] * solar_mass_g / kpc_cm**3 / (mu * proton_mass_g), 'o')

# plt.xlim(20, 30)

plt.show()
