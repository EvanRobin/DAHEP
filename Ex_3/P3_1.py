import matplotlib.pyplot as plt
import numpy as np
import scipy.integrate as integrate
import random
from functools import partial


def Gaussian(x, mu, sigma):
    return (1.0/(sigma*np.sqrt(2*np.pi)))*np.exp(-(x-mu)**2/(2*sigma**2))
#mu (μ) — the mean (center of the peak)

#sigma (σ) — the standard deviation (width of the curve)


# Problem 1
x = np.linspace(-5,5,1000)
f1 = Gaussian(x,0.0,1.0)
f2 = Gaussian(x,1.0,1.0)
f3 = Gaussian(x,0.0,2.0)


plt.plot(x, f1, label = "mu = 0, sigma = 1")
plt.plot(x, f2, label = "mu = 1, sigma = 1")
plt.plot(x, f3, label = "mu = 0, sigma = 2")
plt.legend(loc="upper left")


plt.savefig('/home/evanrobinbrooks/cms-analysis/Ex_3/Problem_1.png')
plt.clf()

'''
print("Probability to produce the new particle with a mass of 205 GeV or more is " + str(100*(integrate.quad(lambda x: Gaussian(x,200.0, 2.0), 205.0, +np.inf))[0]) + "%.")
print("Probability to produce the new particle with a mass with mass between 199 and 201 GeV " + str(100*(integrate.quad(lambda x: Gaussian(x,200.0, 2.0), 199.0, 201.0))[0]) + "%.")
print("Probability to produce the two particles with masses above 203 GeV is " + str(100*(integrate.quad(lambda x: Gaussian(x,200.0, 2.0), 203.0, +np.inf))[0]**2) + "%.")
'''



def integrate_pdf(pdf, low, high, percent=False, **params):
    """
    Integrate a probability density function between `low` and `high`.

    Parameters
    ----------
    pdf     : callable  — the PDF, called as pdf(x, **params)
    low     : float     — lower bound (use -np.inf for -infinity)
    high    : float     — upper bound (use +np.inf for +infinity)
    **params: keyword arguments forwarded to pdf (e.g. mu=..., sigma=...)
    percent : bool      — return as a percentage instead of 0–1 probability
    """
    result, _ = integrate.quad(partial(pdf, **params), low, high)
    return 100.0 * result if percent else result

print(integrate_pdf(Gaussian, 205.0, +np.inf, mu=200, sigma=2))

print("Probability to produce the two particles with masses above 190 GeV is " + str(100*(integrate.quad(lambda x: Gaussian(x,200.0, 2.0), 190.0, +np.inf))[0]**2) + "%.")

