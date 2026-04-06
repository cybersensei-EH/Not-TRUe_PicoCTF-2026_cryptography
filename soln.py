from sage.all import *

# Parameters from public.txt
N = 48
p = 3
q = 509
h_coeffs = [225, 1, 356, 252, 183, 92, 26, 177, 353, 292, 109, 452, 401, 436, 80, 39, 131, 282, 102, 77, 274, 391, 127, 471, 101, 264, 15, 81, 124, 33, 440, 285, 415, 197, 422, 21, 282, 364, 449, 164, 201, 33, 428, 489, 358, 152, 297, 357]
ct_chunks = [[98, 69, 304, 429, 404, 90, 148, 440, 439, 496, 236, 171, 55, 274, 317, 229, 216, 320, 62, 159, 101, 101, 317, 287, 58, 486, 357, 43, 3, 441, 287, 163, 231, 202, 121, 439, 448, 137, 200, 469, 169, 479, 160, 184, 420, 345, 39, 269], [469, 489, 418, 448, 475, 307, 84, 127, 150, 200, 160, 15, 508, 407, 196, 438, 346, 95, 37, 222, 300, 332, 297, 442, 5, 364, 0, 467, 297, 486, 217, 438, 349, 224, 30, 41, 274, 86, 346, 340, 362, 80, 328, 202, 14, 440, 245, 60], [406, 24, 300, 104, 25, 355, 508, 432, 493, 145, 469, 350, 262, 93, 63, 107, 439, 72, 311, 395, 6, 46, 482, 160, 418, 494, 357, 316, 133, 166, 294, 466, 46, 377, 18, 343, 210, 403, 94, 57, 254, 325, 174, 265, 406, 248, 87, 410], [253, 366, 454, 461, 485, 128, 163, 489, 284, 69, 494, 455, 499, 322, 273, 141, 323, 276, 169, 299, 214, 460, 221, 356, 105, 176, 235, 355, 358, 247, 161, 233, 328, 235, 388, 11, 481, 446, 402, 206, 131, 34, 194, 294, 386, 255, 32, 109], [190, 30, 343, 171, 450, 143, 312, 24, 222, 198, 171, 337, 30, 377, 449, 410, 397, 491, 313, 506, 476, 314, 482, 281, 487, 203, 169, 169, 355, 369, 201, 267, 325, 192, 96, 69, 80, 62, 187, 321, 210, 299, 22, 462, 372, 187, 231, 407], [53, 98, 98, 128, 292, 236, 55, 470, 117, 409, 407, 496, 201, 82, 486, 55, 174, 474, 286, 53, 226, 320, 272, 104, 409, 68, 277, 58, 31, 114, 163, 24, 240, 15, 363, 460, 131, 218, 80, 254, 246, 118, 145, 219, 396, 151, 369, 93]]

# Set up Rings
R = PolynomialRing(ZZ, 'x')
x = R.gen()
R_modq = PolynomialRing(Integers(q), 'x').quotient(x**N - 1, 'xbar')
R_modp = PolynomialRing(Integers(p), 'x').quotient(x**N - 1, 'xbar')

# 1. Build the NTRU Lattice
# We want to find f, g' such that f * h - g' = k * q
# Matrix dimension 2N x 2N
# [ I   H ]
# [ 0  qI ]
M = Matrix(ZZ, 2*N, 2*N)

# Fill identity part (top-left)
for i in range(N):
    M[i, i] = 1

# Fill H part (top-right) - multiplication by h mod (x^N - 1)
h_poly = R(h_coeffs)
for i in range(N):
    # This represents (x^i * h) mod (x^N - 1)
    row_h = (x**i * h_poly) % (x**N - 1)
    coeffs = row_h.list()
    coeffs += [0] * (N - len(coeffs))
    for j in range(N):
        M[i, N + j] = coeffs[j]

# Fill qI part (bottom-right)
for i in range(N):
    M[N + i, N + i] = q

# 2. LLL Reduction
print("[+] Running LLL...")
L = M.LLL()

# The first row of the LLL-reduced basis likely contains (f, pg)
# We expect coefficients of f to be -1, 0, or 1.
f_coeffs = L[0][:N]
print(f"[+] Found potential f: {f_coeffs}")

# 3. Decryption
f_poly = R(list(f_coeffs))
try:
    f_p_inv = R_modp(f_poly)**-1
except ZeroDivisionError:
    print("[-] f not invertible mod p, trying another row...")
    # If the first row fails, you'd try L[1], etc., but usually L[0] works.
    f_coeffs = L[1][:N]
    f_poly = R(list(f_coeffs))
    f_p_inv = R_modp(f_poly)**-1

binary_str = ""
for chunk in ct_chunks:
    c = R_modq(chunk)
    # a = f * c (mod q)
    a_poly = (R_modq(f_poly) * c)
    
    # Lift coefficients of a to be in [-q/2, q/2]
    a_list = a_poly.list()
    a_list += [0] * (N - len(a_list))
    a_lifted = []
    for coeff in a_list:
        c_val = Integer(coeff)
        if c_val > q // 2:
            c_val -= q
        a_lifted.append(c_val)
    
    # m = (f^-1 * a) mod p
    m_poly = R_modp(f_p_inv) * R_modp(a_lifted)
    m_list = m_poly.list()
    m_list += [0] * (N - len(m_list))
    binary_str += "".join(str(int(b)) for b in m_list)

# Convert binary to ASCII
flag = ""
for i in range(0, len(binary_str), 8):
    byte = binary_str[i:i+8]
    if len(byte) == 8:
        flag += chr(int(byte, 2))

print(f"[!] Decrypted Flag: {flag}")
