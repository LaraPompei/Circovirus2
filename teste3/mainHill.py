import numpy as np
from scipy.integrate import solve_ivp
import csv
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.interpolate import interp1d

#PARAMETROS
n = 5
eq = 14 + n 
t_store = 1000

alpha_l = 2.3  # Homeostasis rate of innate immune cells
beta_l = 5.2e-5  # Decay rate of innate immune cells due to virus encounter
delta_l = 1.6e-4  # Natural decay rate of innate immune cells

#alpha_ap = 1.5e-3  # Homeostasis rate of immature APCs
alpha_ap = 1.5e-2
#beta_ap = 1e-3  # Maturation rate of APCs
beta_ap = 9e-1
tau = 20 

c_ap1 = 1       # Maximum maturation rate of APCs
c_ap2 = 41      # Half activation constant
c_ap3 = 8e6     # Day the APm start being produced

delta_api = 6.1e-2  # Decay rate of intermediary APC

#gama_api = 2*3.1e-5   #Maturation rate of intermediary APCs
gama_api = 2*3.1e-1

delta_apm = 1.1e0  #Decay rate of mature APCs 
#taum = 20

#alpha_th = 2.17e-4  # Homeostasis rate of CD4+ T cells
alpha_th = 7.17e-1

#beta_th = 1e-5  # Replication rate of naive CD4+ T cells
beta_th = 1e-5
pi_th = 1e-7  # Replication rate of effector CD4+ T cells
delta_th = 2.2e-2  # Decay rate of effector CD4+ T cells

#alpha_tk = 2.17e-4  # Homeostasis rate of CD8+ T cells
alpha_tk = 2.17e-1  # Homeostasis rate of CD8+ T cells

#beta_tk = 1e-7  # Activation rate of naive CD8+ T cells
beta_tk = 1e-8
#pi_tk = 1e-8
pi_tk = 1e-8  # Replication rate of effector CD8+ T cells
#delta_tk = 3e-4  # Decay rate of effector CD8+ T cells
delta_tk = 3e-2

#alpha_b = 5.5e1  # Homeostasis rate of B cells
alpha_b = 5.5e5
pi_b2 = 9.27e-7  # Activation rate of T-dependent B cells


#beta_ps = 4.5e-4  # Differentiation rate of active B cells into short-lived plasma cells
beta_ps = 4.5e-5

#beta_pl = 6.61e-3  # Differentiation rate of active B cells into long-lived plasma cells
beta_pl = 6.61e-12  # Differentiation rate of active B cells into long-lived plasma cells

beta_bm = 1e-5  # Differentiation rate of active B cells into memory B cells

delta_ps = 7.61e1  # Decay rate of short-lived plasma cells

delta_pl = 3.2e-1  # Decay rate of long-lived plasma cells
gama_bm = 4.75e-2  # Differentiation rate of memory B cells into long-lived plasma cells

pi_bm1 = 1e-4  # Proliferation rate of memory B cells
pi_bm2 = 2.5e3  # Maximum growth constant

#pi_ps = 19e-4  # Antibody secretion rate per unit of short-lived plasma cells
#c_ps1 = 2.03e-2
#c_ps1 = 5.8e7
#c_ps2 = 15      #dia da subida
c_ps1 = 3.98e-5# 1.51e6 
c_ps2 = 5.3e-7
c_ps3 = 9.03e4

#c_ps4 = 40.0
#c_ps5 = 5.0

c_pl1 = 4.6e-3
c_pl2 = 50.5    #dia da subida
c_pl3 = 60.0
c_pl4 = 80.0
c_pl5 = 21.0

#delta_IgM = 4.42e-1  # Decay rate of IgM
delta_IgM = 1.14e0#5.42e1  # Decay rate of IgM
#delta_IgG = 3.39e-1  # Decay rate of IgG
delta_IgG = 3.29e4  # Decay rate of IgG

c_apm1 = 1
c_apm2 = 20
c_apm3 = 2e4

alpha_b1 = 5.5e2 #B1 cell Homeostasis rate
pi_b1 = 4.83e-7  # Activation rate of T-independent B cells
 
# Initial Conditions
V0 = 9570.81
L0 = 9.04e6
Ap0 = 0.83e6
Apm0 = 0.0
Thn0 = 1.56e6
The0 = 0.0
Tkn0 = 0.91e6
Tke0 = 0.0
B0 = 1.39e6
Ps0 = 0.0
Pl0 = 0.0
Bm0 = 0.0
A0 = 0.0
B10 = 1.39e6 * 0.1

# Differential equations
def f(t,y,d_spline_x):
    dydt = np.zeros(eq)
    #virus
    dydt[0] = 0 if t > 54 else d_spline_x(t)
    #Apresentadora naive
    dydt[1] = alpha_ap * (Ap0 - y[1]) - beta_ap * y[1] * ((c_ap1 * y[0]**c_ap2) / (c_ap3**c_ap2 + y[0]**c_ap2))
    #Apresentadora ideal
    dydt[2] = beta_ap * y[1] * ((c_ap1 * y[0]**c_ap2) / (c_ap3**c_ap2 + y[0]**c_ap2)) - delta_apm * y[2]
    #Apresentadora intermediaria 
    dydt[14] = (n*(y[2] - y[14]))/tau
    #Apresentadora Madura
    for i in range(eq-n+1,eq):
        #print(i-1,i)
        dydt[i] = (n * (y[i-1] - y[i]))/tau 
    #T helper naive
    dydt[3] = alpha_th * (Thn0 - y[3]) - beta_th * y[eq-1] * y[3]
    #T helper efetora 
    dydt[4] = beta_th * y[eq-1] * y[3] + pi_th * y[eq-1] * y[4] - delta_th * y[4]
    #T killer naive
    dydt[5] = alpha_tk * (Tkn0 - y[5]) - beta_tk * y[eq-1] * y[5]
    #T killer efetora 
    dydt[6] = beta_tk * y[eq-1] * y[5] + pi_tk * y[eq-1] * y[6] - delta_tk * y[6]
    #B
    dydt[7] = alpha_b * (B0 - y[7]) + pi_b2 * y[4] * y[7] - beta_ps * y[eq-1] * y[7] - beta_pl * y[4] * y[7] - beta_bm * y[4] * y[7]
    #Ps
    dydt[8] = beta_ps * y[eq-1] * y[7] - delta_ps * y[8]
    #Pl
    dydt[9] = beta_pl * y[4] * y[7] - delta_pl * y[9] + gama_bm * y[10]
    #Bm
    dydt[10] = beta_bm * y[4] * y[7] + pi_bm1 * y[10] * (1 - y[10] / pi_bm2) - gama_bm * y[10]
    #IgM
    #dydt[11] = ((c_ps1* y[8]**c_ps2) / (c_ps3**c_ps2 + y[8]**c_ps2)) - delta_IgM * y[11]
    dydt[11] = c_ps1* y[8] + c_ps2 * y[13] - delta_IgM * y[11]

    #IgG 
    dydt[12] = c_pl1 * y[9] - delta_IgG * y[12]
    dydt[13] = alpha_b1*(B10 - y[13]) - pi_b1*y[0]*y[13]
    return dydt

data = np.genfromtxt('../dados/pcv2a_exponencial.csv', delimiter=',', skip_header=1)
told = data[:, 0]
xold = data[:, 1]

spline_x = PchipInterpolator(told, xold)
#t = np.linspace(told.min(), told.max(), 500)

# Initial Conditions Vector
y0 = np.array([V0, Ap0, Apm0, Thn0, The0, Tkn0, Tke0, B0, Ps0, Pl0, Bm0, A0, A0, B10])
for k in range(eq-n, eq):
    y0 = np.append(y0,Apm0)
#print(f"len(y0) = {y0.size}")

# Time range
t0 = 0
t_final =140 
h = 0.001
t_eval = np.linspace(t0, t_final, int((t_final-t0)/h)) 
c_ap3 = spline_x(t_eval).max()*0.8
# Solve the system using solve_ivp
solution = solve_ivp(f, [t0, t_final], y0, method='LSODA', t_eval=t_eval, args=(spline_x.derivative(1),))


# Interpolate model onto experimental times
t_values = solution.t
y_values = solution.y.T  

filename = "output_python.csv"
labels = ['Time', 'V', 'Ap','Api', 'Apm', 'Thn', 'The', 'Tkn', 'Tke', 'B', 'Ps', 'Pl', 'Bm', 'IgM', 'IgG', 'B1']
for i in range(0, n):
    labels.append('Ap'+str(i))

#print(told.max())
with open(filename, mode='w', newline='') as file:
    writer = csv.writer(file)
    writer.writerow(labels)  # Write header
    for i in range(len(t_values)):
        writer.writerow([t_values[i]] + list(y_values[i]))  

target_antibody_data = np.genfromtxt('../dados/IgM_pcv2a.csv', delimiter=',', skip_header=1)
t_exp = target_antibody_data[:, 0]
IgM_exp = target_antibody_data[:, 1]

model_antibody_interp = interp1d(t_values, y_values[:,11], kind='linear', fill_value='extrapolate')

IgM = model_antibody_interp(t_exp)

l2_error = np.linalg.norm(IgM - IgM_exp)
l2_rel_error = l2_error / np.linalg.norm(IgM_exp)

print("L2 norm error (absolute):", l2_error)
print("L2 norm error (relative):", l2_rel_error)


print(f"Data successfully saved to {filename}")
#printing the spline

#tt = np.linspace(told.min(), told.max(),1000)
#xx = spline_x(tt)
#dx = spline_x(tt,1)

#plt.figure(figsize=(8, 5))
#plt.plot(tt, xx, label="PchipInterpolator", linewidth=2)
#plt.xlabel("time")
#plt.ylabel("value")
#plt.title("Viremia spline fit")
#plt.legend()
#plt.tight_layout()
#plt.show()

    # Plot derivative
#plt.figure(figsize=(8, 5))
#plt.plot(tt, dx, linewidth=2)
#plt.xlabel("time")
#plt.ylabel("d(value)/dt")
#plt.title("Derivative of viremia spline")
#plt.tight_layout()
#plt.show()
