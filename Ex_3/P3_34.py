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

def random_pdf(pdf, N, x_min, x_max):
    x_rand = []
    n_tries = 0
    while (len(x_rand) < N):
        n_tries += 2
        (x,y)= (random.uniform(x_min,x_max), random.uniform(0.0,1.0/np.sqrt(2*np.pi)))
        if(pdf(x) > y):
            x_rand.append(x)
    print("I had to generate " + str(n_tries) + " random numbers to draw " + str(N) + " random numbers according to a given PDF.")
    return x_rand

def CDF(pdf, x_min = -5.0, x_max = 5.0, steps = 1000):
    cdf = []
    for i in np.linspace(x_min,x_max,steps):
        cdf.append((integrate.quad(lambda x: pdf(x), -np.inf, i))[0])
    return cdf

def pdf_1(x):
    return Gaussian(x, 0.0, 1.0)


cdf = CDF(pdf_1)

N = 10000
x_rand = random_pdf(pdf_1, N, -5.0, 5.0)
plt.title("Acceptance-rejection method")
plt.hist(x_rand, bins = 20, label="MC toys")
plt.savefig('/home/evanrobinbrooks/cms-analysis/Ex_3/Problem_34.png')
plt.clf()

# Problem 5
def random_pdf_fast(pdf, N, x_min, x_max):
    x_rand = []
    x = np.linspace(x_min,x_max,1000)
    cdf = CDF(pdf, x_min, x_max)
    n_tries = 0
    while (len(x_rand) < N):
        n_tries += 1
        u = random.random()
        index = np.argmin(np.abs(np.array(cdf)-u))
        x_rand.append(x[index])
    print("I had to generate " + str(n_tries) + " random numbers to draw " + str(N) + " random numbers according to a given PDF.")
    return x_rand


x_rand = random_pdf_fast(pdf_1, 10000, -5.0, 5.0)


plt.title("Inversion method")
plt.hist(x_rand, bins = 20, label="MC toys")
plt.savefig('/home/evanrobinbrooks/cms-analysis/Ex_3/Problem_5.png')
