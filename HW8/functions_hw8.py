# Useful functions for HW8
import numpy as np
import scipy
import scipy.signal as signal
import matplotlib.pyplot as plt
%matplotlib inline


def freqz_m(b, a):
    # Modified version of scipy.signal.freqz()
    # db    = Relative magnitude in dB computed over 0 to pi radians
    # mag = absolute magnitude computed over 0 to pi radians
    # pha   = Phase response in radians over 0 to pi radians
    # W     = 501 frequency samples between 0 to pi radians
    # H     = The frequency response, as complex numbers.
    # b     = numerator polynomial of H(z) (for FIR: b=h)
    # a     = denominator polynomial of H(z) (for FIR: a=[1])

    W, H = scipy.signal.freqz(b, a, 1000, 'whole')
    # print(H)
    W = W[0:501]
    H = H[0:501]
    mag = np.abs(H)
    db = 20 * np.log10((mag) / np.max(mag))
    pha = np.angle(H)
    return db, mag, pha, W


def u_buttap(N, Wc):
    # b, a = u_buttap(N, Wc);
    # b = numerator polynomial coefficients of Ha(s)
    # a = denominator polynomial coefficients of Ha(s)
    # N = Order of the Butterworth Filter
    # Wc = Cutoff frequency in radians/sec
    z, p, k = scipy.signal.buttap(N)
    p = p * Wc
    k = k * (Wc ** N)
    B = np.real(np.poly(z))
    b0 = k
    b = k * B
    a = np.real(np.poly(p)) 
    return b, a

def afd_butt(Wp, Ws, Rp, As):
    # b, a = afd_butt(Wp, Ws, Rp, As);
    # b = Numerator coefficients of Ha(s)
    # a = Denominator coefficients of Ha(s)
    # Wp = Passband edge frequency in rad/sec (Wp > 0)
    # Ws = Stopband edge frequency in rad/sec (Ws > Wp > 0)
    # Rp = Passband ripple in +dB (Rp > 0)
    # As = Stopband attenuation in +dB (As > 0)
    if Wp <= 0:
        print('Passband edge must be larger than 0')
        return
    if Ws <= Wp:
        print('Stopband edge must be larger than Passband edge')
        return

    if (Rp <= 0) or (As < 0):
        print('PB ripple and/or SB attenuation ust be larger than 0')
        return
    N = np.ceil(np.log10((10**(Rp / 10) - 1) / (10**(As / 10) - 1)) /
                (2 * np.log10(Wp / Ws)))
    print('*** Butterworth Filter Order = {} \n'.format(N))

    Wc = Wp / ((10**(Rp / 10) - 1) ** (1 / (2 * N)))
    b, a = u_buttap(N, Wc)
    return b, a

def imp_invr(c, d, T):
    # Impulse Invariance Transformation from Analog to Digital Filter
    # b = Numerator polynomial in z^(-1) of the digital filter
    # a = Denominator polynomial in z^(-1) of the digital filter
    # c = Numerator polynomial in s of the analog filter
    # d = Denominator polynomial in s of the analog filter
    # T = Sampling (transformation) parameter
    R, p, k = signal.residue(c, d)
    # R = R[::-1]
    # p = p[::-1]
    p = np.exp(p * T)
    b, a = signal.invresz(R, p, k)
    b = np.real(b)
    a = np.real(a)
    return b, a
