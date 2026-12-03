import matplotlib.pyplot as plt
import numpy as np
import scipy.integrate as integrate
import random
from functools import partial

def Gaussian(x, mu, sigma):
    return (1.0/(sigma*np.sqrt(2*np.pi)))*np.exp(-(x-mu)**2/(2*sigma**2))
#mu (μ) — the mean (center of the peak)

#sigma (σ) — the standard deviation (width of the curve)

x = np.linspace(-5,5,1000)

# Problem 2
def CDF(pdf, x_min = -5.0, x_max = 5.0, steps = 1000):
    cdf = []
    for i in np.linspace(x_min,x_max,steps):
        cdf.append((integrate.quad(lambda x: pdf(x), -np.inf, i))[0])
    return cdf


def pdf_1(x):
    return Gaussian(x, 0.0, 1.0)


cdf = CDF(pdf_1)
plt.plot(x, cdf, label = "CDF(x)")
plt.legend(loc="upper left")
plt.savefig('/home/evanrobinbrooks/cms-analysis/Ex_3/Problem_2.png')
plt.clf()