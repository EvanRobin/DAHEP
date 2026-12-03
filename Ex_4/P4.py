import matplotlib.pyplot as plt
import numpy as np
import scipy.integrate as integrate
import random
import uproot
from scipy.optimize import brentq
from scipy import stats
from iminuit import Minuit
from iminuit.cost import UnbinnedNLL

# Problem 1
t = np.loadtxt("/home/evanrobinbrooks/cms-analysis/Ex_4/decay.txt")

plt.hist(t, bins = 50)
plt.xlabel('t [s]')
plt.ylabel('N')
plt.savefig("/home/evanrobinbrooks/cms-analysis/Ex_4/Problem_1.png")
plt.clf()


# Problem 2
def decay_pdf(t,tau):
    return (1./tau)*np.exp(-1.0*t/tau)#exponential decay function

x = np.linspace(0, 10., 1000)

f1 = decay_pdf(x, 1.0)
f2 = decay_pdf(x, 2.0)
f3 = decay_pdf(x, 0.5)

plt.plot(x, f1, label="τ = 1.0")
plt.plot(x, f2, label="τ = 2.0")
plt.plot(x, f3, label="τ = 0.5")
plt.xlabel('t [s]')
plt.ylabel('N')
plt.legend(loc="upper right")
plt.savefig("/home/evanrobinbrooks/cms-analysis/Ex_4/Problem_2.png")
plt.clf()

print(f"Probability is {100*(integrate.quad(lambda x: decay_pdf(x, 2.0), 0.0, 1.0))[0]} %")#kinda like probability of an atom decaying in the first second

# Problem 3
x = np.linspace(0., 8., 1000)
l = decay_pdf(1.0, x)#so time is fixed at one 1 second and we mishmash theta
plt.plot(x, l)
plt.xlabel('τ [s]')
plt.ylabel('L(τ)')
plt.savefig("/home/evanrobinbrooks/cms-analysis/Ex_4/Problem_3.png")
plt.clf()

# Problem 4
def lnL(tau, N, sum_t):
    return 2.0*N*np.log(tau) + 2.0*sum_t/tau #-2ln(L)

x = np.linspace(0.5, 1.5, 1000)
logLikelihood = lnL(x, len(t), sum(t))
plt.plot(x, logLikelihood)
plt.xlabel('τ [s]')
plt.ylabel('-2lnL(τ)')
plt.savefig("/home/evanrobinbrooks/cms-analysis/Ex_4/Problem_4.png")
plt.clf()

index = np.argmin(np.array(logLikelihood))#np.argmin() finds the position of the smallest value in the array

tau_hat = x[index] #this is the matching tau
print("Exact tau = ", np.mean(t))
print("Maximum likelihood estimator for mean lifetime is " + str(tau_hat))

def moved_lnL(tau):
    return lnL(tau, len(t), sum(t)) - (logLikelihood[index] + 1.0)

sigma_down = tau_hat - brentq(moved_lnL, 1.0, x[index])
sigma_up = brentq(moved_lnL, x[index], 1.5) - tau_hat

print("Sigma_up uncertainty = " + str(sigma_up))
print("Sigma_dn uncertainty = " + str(sigma_down))

#Problem 5
# Problem 5
cost = UnbinnedNLL(t, decay_pdf)
m = Minuit(cost, tau=1)
m.limits["tau"] = (0.5, 5)
m.migrad()
m.hesse()
print(f"Minuit estimation: tau={m.values['tau']}±{m.errors['tau']}")