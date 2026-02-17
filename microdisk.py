import matplotlib
import matplotlib.pyplot as plt
import meep as mp
import numpy as np


#########################################
# 1. set general parameters 
#########################################

# wavelength 
# https://www.sciencedirect.com/science/article/abs/pii/S0080878420300107#:~:text=SiV%E2%88%92%20centers%20show%20a%20ZPL,1B).

base_length = 1 # micron
wavelength = 0.738
r_d = 1.4687*wavelength
h = 0.9491*wavelength
a_1 = 0.5234*wavelength
a_2 = 0.3406*wavelength
d_1 = 0.3561*wavelength
d_2 = 0.3561*wavelength
r_h1 = 0.1875*wavelength
r_h2 = 0.1562*wavelength


hex_trace = 3
hole_locations = []
taper = 0
for i in range(hex_trace + 1):
    if i % 2 == 0:
        hole_locations.append((0, i * a_1))
        if i != 0:
            hole_locations.append((0, i * -a_1))
        start_x = 0
        to_add = hex_trace - taper
        taper+=1
    else:
        start_x = a_1 / 2
      
    for j in range(to_add):
        if i % 2 == 0:
            hole_locations.append((start_x + (j + 1) * a_1, i * a_1))
            hole_locations.append((-(start_x + (j + 1) * a_1), i * a_1))
            if i != 0:
                hole_locations.append((start_x + (j + 1) * a_1, -(i * a_1)))
                hole_locations.append((-(start_x + (j + 1) * a_1), -(i * a_1)))
        else:
            hole_locations.append((start_x + (j) * a_1, i * a_1))
            hole_locations.append((-(start_x + (j) * a_1), i * a_1))
            hole_locations.append((start_x + (j) * a_1, -(i * a_1)))
            hole_locations.append((-(start_x + (j) * a_1), -(i * a_1)))
      



# print(len(hole_locations))
# plt.scatter(*zip(*hole_locations))
# plt.show()



RESOLUTION = 5.0
DPML = 1.


# meep geometry params
RADIUS = r_d
PAD = 0.05      # distance from nearfield box to PML
DIST_NFB = 1.5  # distance from radius to the nearfield box
INDEX = 2.417
HEIGHT = h

# frequency information
# FCEN = base_length / wavelength


FCEN = 1.3206300770213746

# From Harminv calculations

# Mode(freq=1.3206300770213746, decay=6.906775598635862e-05, Q=-9560.39513779924, amp=(-0.1378139305108105+0.1778829322999135j), err=(4.156887773017915e-06+0j))
# Mode(freq=1.350772053061886, decay=-6.942842672930658e-05, Q=9727.80254929577, amp=(1.158385762219469-0.05471889689903815j), err=(3.068173953614623e-06+0j))
# Mode(freq=1.3689047853616725, decay=0.0024178261445913863, Q=-283.0858596727223, amp=(0.022008832534346563-0.28706006884822743j), err=(4.8914724828389515e-05+0j))
# Mode(freq=1.3824043598637803, decay=0.00030424672106080664, Q=-2271.8475897518274, amp=(-0.16409491858511271+0.535874500400551j), err=(4.01016325518282e-05+0j))

DF = 0.1

# determine cell size

dx = (RADIUS + DIST_NFB + PAD) * 2.
dy = dx
dz = (HEIGHT + DIST_NFB + PAD)


cell_size_nodpml = mp.Vector3(dx,dy,dz)
cell_size = mp.Vector3(dx + 2.*DPML, dy + 2.*DPML, dz + DPML)



#########################################
# 2. create geometry
#########################################


geometry = []
disc = mp.Cylinder(
    radius=RADIUS,
    material=mp.Medium(index=INDEX),
    height=HEIGHT
    )
geometry.append(disc)




#########################################
# 3. create source
#########################################

sources = []

# putting the source near the edge (95% of the radius)
source_xpos = 0.95 * RADIUS
source_center = mp.Vector3(source_xpos, 0)

src = mp.Source(
    mp.GaussianSource(
        FCEN,
        fwidth=DF,
        ),
    component=mp.Ex, # radially polarized
    center=source_center,
    )
sources.append(src)

#########################################
# 4. simulation
#########################################

# def simulation
sim = mp.Simulation(
    cell_size=cell_size,
    resolution=RESOLUTION,
    geometry=geometry,
    sources=sources,
    boundary_layers=[mp.PML(DPML)]
    )


print('\ncheck visualization...\n')

# sim.plot3D()


print('\nCheck resonant frequencies')
h = mp.Harminv(mp.Ex, source_center, FCEN, DF)
sim.run(
    mp.after_sources(h), # return frequencies to prove that FCEN is resonant
    until_after_sources=100/FCEN 
    )

print('\nrunning...')

sim.reset_meep()

# run simulation
sim.run(
    until_after_sources=200/FCEN # run for 100 periods
)





# exit()

#########################################
# 5. saving output (until after sources)
#########################################

# dielectric = sim.get_array(
#     component=mp.Dielectric,
#     size=cell_size_nodpml,
#     center=mp.Vector3()
#     )
# dielectric = np.transpose(dielectric)

# Ez = sim.get_array(
#     component=mp.Ez,
#     size=cell_size_nodpml,
#     center=mp.Vector3()
#     )
# Ez = np.transpose(Ez)

# # plotting

# fig, ax = plt.subplots()

# ax.imshow(
#     dielectric,
#     cmap='binary',
#     origin='lower'
#     )

# im = ax.imshow(
#     np.abs(Ez),
#     origin='lower',
#     alpha=0.9,
#     norm=matplotlib.colors.LogNorm()
#     )

# plt.colorbar(im,label=r'$|E_z|$')

# ax.set_axis_off()

# fig.savefig('pattern_start.png',dpi=100,bbox_inches='tight')


# plt.show()


# #########################################
# # 9. plotting farfield
# #########################################

# # fig, ax = plt.subplots(
# #     subplot_kw={'projection' : 'polar'}
# #     )

# # ax.plot(angles, Pr/np.max(Pr))


# # fig.savefig('farfield.png',dpi=100,bbox_inches='tight')

# #########################################
# # 10. saving output (after farfield calculation)
# #########################################

# Ez = sim.get_array(
#     component=mp.Ez,
#     size=cell_size_nodpml,
#     center=mp.Vector3()
#     )
# Ez = np.transpose(Ez)

# fig, ax = plt.subplots()

# ax.imshow(
#     dielectric,
#     cmap='binary',
#     origin='lower'
#     )

# im = ax.imshow(
#     np.abs(Ez),
#     origin='lower',
#     alpha=0.9,
#     norm=matplotlib.colors.LogNorm()
#     )

# plt.colorbar(im,label=r'$|E_z|$')

# ax.set_axis_off()

# fig.savefig('pattern_end.png',dpi=100,bbox_inches='tight')
# plt.close(fig)



