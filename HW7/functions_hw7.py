# Useful functions for HW7
import numpy as np
import scipy.signal
import scipy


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


def freqs_m(b, a, wmax):
    w = np.arange(0, 501) * wmax / 500
    W, H = scipy.signal.freqs([b], a, w)
    mag = np.abs(H)
    db = 20 * np.log10((mag) / np.max(mag))
    pha = np.angle(H)
    return db, mag, pha, w
