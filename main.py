"""Fastest Python factorer for batches of up to 128 integers below 2^62.

Strategy (see README for the measured rationale):

* Small factors are stripped with ONE gcd against the primorial of the
  primes below 1000 (the gcd runs in C and replaces 168 Python-level
  trial divisions).
* Primality: tiered deterministic Miller-Rabin for smaller residuals;
  for large ones Baillie-PSW (strong base-2 test + strong Lucas test
  with Selfridge parameters), which is deterministic below 2^64 and
  cheaper than seven modular exponentiations in Python.  A residual
  below 1009^2 with no factor below 1000 is prime outright.
* Composites: perfect-square / cube checks, a few Fermat steps, then
  one gcd against the primorial of the primes in [1009, 10000] to
  catch a mid-size factor in C.  What remains is split by a portfolio:
  Pollard-Brent rho capped at a few thousand steps (cheap factors),
  then Pollard p-1 and Williams p+1 stage-1 tests whose heavy lifting
  is a single C-level pow() / Lucas chain (they win whenever p-1 or
  p+1 is smooth, which is often enough at these sizes), then rho
  resumed without losing its place, deeper p-1 chunks, and finally
  rho to completion.
* Duplicate inputs are answered from a cache.

Reads /input/<id>.in and writes /output/<id>.out on the grader;
falls back to stdin/stdout for local testing.
"""

import os
import sys
from math import gcd, isqrt

_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739,
    743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937,
    941, 947, 953, 967, 971, 977, 983, 991, 997,
)
# Product of _PRIMES (1380 bits), as a hex literal so it parses in C.
_PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696
# Deterministic for every n < 2^64; only a fallback if the Lucas
# parameter search ever failed to find a D (perfect squares).
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# Rho evaluation caps between smoothness stages (measured; README).
_RHO_CAP1 = 4096
_RHO_CAP2 = 8192
_RHO_CAP3 = 16384

# Hex literals so they parse in C at import: the primorial of the
# primes in [1009, 10000], and the Pollard p-1 exponents
# lcm(1..2000), lcm(1..5000)//lcm(1..2000), lcm(1..10000)//lcm(1..5000).
_PRIMORIAL_MID = 0x2826cf2c5bcf1dd205c9ec7b5b9360afd8098eeb0220633031dccc23d7e4b24231a20c2dfbd41428fa3d488af20c3293a8bc101ebbf53975cbdafcbd43e246cfa61353f5d6c3071a278f3ebb46efd2dc288ccbbb580e91b870161fbf7a825748e70643b9c157695ff41158b7c1b5b7db2c667d6d9e61c2026a892298ed12443453d902647b87f9196d518cad03abc8428cd6fd66651c4e998be6081db858f136ea15f34c00ad5694b8e50e636a67947e09bbd6935237046f9c1de990c7b7165bea8361e7c0319f5ecb4fb55e31a7590a0210d4def5202e6fcc5a6edcdb219af384f0b43fba0fdedd113f7c8d7e2037b81a22842e4580272de9bc88236062461b5fe66f09e9353650265e098f7a72dc0e1892069f7cb28e8c02f192c8202ca8b8d17b4370d0b5841542c22cdabdffa0828f47830afa7a76e4b54ac13ec3b022cb9851ddb3cf965ccc7fd383a19c9f9d2f1e7db798ae9bd1c3ccfb2f940848313139b8107e2b258545ca52c49647aa706fc2f3d405f4b56ca345851c9cd6813fe708eb7402ca67d925bf5ef7717ddeb3d51149c13b217903e3b81b42fecf98c2733ebace10457ea643ec71a6d00676d3effa88895916dd2b633e971f1fe61c2864b6ca93a1d20b5c0185abb0c0bdbe3f800876c77f88ac2d0be08741f0edaea72c6a38655fe4a000f1848185833a7a62e2aab60a2e8f0d13a2c2a71359d79e4aac779f25f654267d143f56d33521f1e26f139c58d32c3e62fe616e4b4c0e3a76a4a7b3679f19a2df7fc0c8828b460c4ea61d30fbb926a6eac4140bb738c894dac3f6cd1324fd1615e264abab4cfe28783d2ef9a97d33ce8b7e54537ab2e286cd08e6945364112579865f985d0c8d4d30579f33c6d0f1b5e54dd23ecb3424bbc7d8bd1165338d6a6acad3696c73e90ecc7867a7482ca564462830039714d83e31f8b90da9ed4709e325cad9ec7fd67a28235f3998c918d505237e9baf23373bac09df7db3a458632dfeaaeef1b794ea6d8df73499fc84cb771dde43bacbe5b61be658b9eb17846bfac5f7853b372f4c753b8618179bb5410fd790d0f1225056912c0c4b2bad61b98327ef04a50cf0a951e0eb5fe0c05d63b73c3a1b686a1b5189a732cfe0683bdbb9a5e2d3a0c8b7a0f50bf6572c7c2b3b391fbe0030f0a45396985f096f42086360344982af5766cea7d02f7677b570aa9406427f8a707e080b368f5b28e88d0f1c0d53647c9efb3a4e8643e1a35fdce42f3a7a688d7f4d5d848e10b8aa4787cae2790c3945b14ad90d12a59b440911cd342c3a1fff27d723244d9c8d62f0cb123a7fc1fdb9d56bd74f9f08ef4dc46642f847a023dae4f0bd54f144156836507ab4b984b0291e056bab86b2944c27b5a6f226be8c682b7f9affe7ef21034cc9654d0ab95e6419fabf08798d22154a4048900f5a98960ca6b382696867681a1b8adf718234b15bc8a1faff1105f2caa0e50a83090329257b726d6e1a5f4ccc14c16fe28d4ad7efb2556122def1e592d0aad96d1e510ceef55f726379cd37e20ad25a2ffdb116d94522686f32086616a3b5af1a404e131e9a7233b7b660d24ea64be113f49d1a4bb6f6758b92b95b866b6d4ad90fd390bdefaf825e9603bf9a59785b4196de947c0490fe44c907e242f83d292ab381ddfb8cefd72f57cc16f4387eb231cfeb814ac07b83b9549de9184e1317fd2f1769abaf51a5c946c67efd88884a600e268f6cc07931a243b0b66d1cb74230968a10169c58651801244effafac7cd1b246803d4782371d534909bd1aa2159f004b9303276de80195734279f9c625b355613ff0c958a401b167ac9e2d4f087b05d3a7375c00dd7aa811d34bfa905259d0b1a21786890d00c35ed356bbc34561445884c0dd9ea2439825e09f355aff32be24a480cf0f567ad0ef9961b1dddca28401d180c5a10744f721943d509a0384bc1ecd7f81a9c52a89bd4c59f9c0ffcdca3b239c80853ad85dc60feaede11610a96a44e221f73df4c8d7d3aa3f05d9fd9a5f064a788e85198c11b202bb3d5bda158453e23909840cb2322dc0254f1845f7f8b7c36fb52e79d651bc0b1df064ed11c4f6e33b577dc64de08d6a14f7fe77b589e1e8d51227f66ad24b98c62f9ef59f8684e96fc3d53b12e2a397316cd6acdb5e35c19b19404a44178b893b11bbfa36b80b28bb47d41f31f891f1589a5adf2979c4132585f988477a3ecafa92168c5282c63d1372cba05235970d0f21793dd114bf0a1bae18f5d639c6f302845cabc30faf739   # product of primes in [1009, 10000]
_LCM_2000 = 0x29cc98f1d1fbce21a00e13ac869ef78b6a4b32f0b371ea76dde82725a850ddd0bbdb685b0958fd0a73c26f1c9831d4f6076216deab73d583ce51fe81211dbede765b6a3d624680e19cb123b58584f190ea85b0e4ea8cc33c11192ff3e2ef726ca135307e6e6fb3b3b44ec3eaea990eb4ba036149aabb72915304d4755161dd21b03198bc05d0b916de7a8c687328f07842fcaaab61af9a1d966b7d0b815d50ca3d560ced8259bb0dfde9c908d005b9dd4e5d9275052296d8c14c753cabbf52769242c2de26043e2c544e72862409c10a26c5f8bf19d93347099741b6bd43677ae51c73f18f509c613d574d168628e8a6ae2e49c797086aec2576833eee8655cd61bad27a55245fa436c63095cab87bf4afabc56c422563953f28f2cfa0e432da15780355bfc5a098ae55bb7d5becb4256005afe4fb4a96293d8e91342a17b34ffa12532ca6356ffde7dd57f6cba0a64d2f8f9752e2c4a5d24cab886f36a1318648054f2cb3ce5400        # lcm(1..2000)
_LCM_RATIO = 0x236a0d7ba40c2030bb36e27f4fe590a862b3bba61b06e063063efdb06c8a7722e64fd9294823f74d35f9bca0aab216c80ccce5f227d3dca171548e17934a9d6a2fbfa147cf4cd714b8e69c94046d8a2875625536d5ac984cd8cf84d00790c53f50ee3eb505bc20aad8147cbbeddad91c9448eb802c33b51b4c2f7e3e0ee7f8ef01282264f247ce09bec7560ed4702c0ba1b3f9275c57569275f1c1333adb14cc28fc34239492fca966c9c57eaa0d4171866865e80fbe2f18207f7a1eda078b271f859159c30bc643e89a93a83b62a4a9f5136285b71bb40088aa3eb974df0afe7c8349932413ab2bc61d75eae3c6b9322eacac06713bb7d949f23c46976f339859e68680c80fe2375f624ac0f03840995c538d5f661ad5fdeca7df175fe2281e6f8ddff4f449c46f5ba2526ee01e12e7e6e6ce84d9c93bcb2069cd6effd8f96bc0ef4fd83567b1d7ada730c205c8d22c5a557b7c562069e18d0d9c48cf9d62cd8c3f2f45a8a6cb708eef8ca44612eb67fc30f090821e413107801a636599407ead9243ff23b038105dc1ba338218b99645f330446a3da4015ed3d3f00d8065f4dea4baffe1c76abe000a8027c10da21a38ea1a32feda4e4763c8739ea150552d4ddc9f2f02b7ae2a5adc692266feffe488708699a905048b4efd35f9b437131f01e26e092b5fc2affef90bfbdd63a3028ae60fa3c0d8e0ea4835a5e748f86c376d18bdef9afa7df024c9ab0c8dec84ee341eb130287285003eb9adf9980c       # lcm(1..5000) // lcm(1..2000)
_LCM_RATIO2 = 0xd6afce2141730aa8c3e009859574a6169c7070d2cf53babac06f69e156c91ddc095e4cb0a8c13ab07fe08b8d4988af9cb18a5b5addc6c9e3a21e08eecd304af50dfa02bb07f9b5939b8ede38ea3241a5375ee25ad7c4aa7131ba3dd5ba0456ccc7eb4d4f08fbf5247be32f689f37b907acd5e95a573bf23a337b6ea71a33a2d9c766b877889ded84cd5553c49e9a9a14e143a0426d6676688067acc9ac8fd1c6af9fd845653eea9a41bab9531b07ec4ab5d5583fd30512e493a37474caa7b953803dfaf77b4867a67827fe463b355bc8be15218a872d7ec0eb1c3fbef9d9860d968057b111a6e4b8dad114ec79fb906b69688cc8a77d41e9707bedf229daa21aaed5a7f5aa8eefebe8277575dbf7f7e042069c21da8c9d135730509485364e81914f00e44d6b27937a5feadc8502f42f671be45f48b54f7539f2d7b0c94462c77e2c70c572f5196fc0892c60869339d10f1416745342b0a19e485a0e2234ccf04c7bf014e97c85b220710fba6a8ebef0c89a68e79d123ca58277b2bab1e7f9f95c9afc25494133276cd4490bb7063db209bbd2da6b3496a8975bd14627fd29e345ea8e6ec8c7ef40d3181acdff2c0a73ff40682210ee6089fe9e0b2b394427fce94a4c3649eaffe9f3be0e4d87a457909f6f283d16d3c94f91ece98e08f2f80df9bd00743a9bf7bad7624531c576675de346669e0a3420747c2826c0a8140d352d5b41db2a46db4a7791cf66e4ca620fb5474676f36ce3738942ab63be8c86441ce925ebf56e6f09694de6102ff4778d9d893c8581168bd2245ac637bc26351b978b61f6411764e13ce381fe230388b13988d0f24e400728565f82fc9ad70a9df5a357742e4369a717381fca8405e65b3d1229e4b45584d5286193d3f0efdd06a609ab34f8ff8b0215eab90f8b6958d351fe96ae43232fdca6740e0d5798e6e4cbf7e69c428beb9d2b55ca2c9a18856d69fb6364e17a1b7086a5f398e7a9fa3bc0abfcb297205285900dae2b6e4096b4ee800c2bf8ea9d444a952729628afae9c7dd5abe37884d08aab26fac2f18987f021813f64a0717028cd2b752ae6651a555ab36752d369247b4ec82f72a1ec690ffa72311d3ea3ffc64d83ea129093b60cb425a7799831e43169bc5c31b78d64fbc401319af3799b891d5e5bf61e368e72882d9f7a9f09fd1da24f5e73d154ea0c2c693a11a7992e042439065a377969f51e292f8606a4192a8714b6bfc7db18bc9fb5b219c24e4994cf4ec308b5d8e76e44ebc7bc8d80baee      # lcm(1..10000) // lcm(1..5000)


def _jacobi(a, n):
    """Jacobi symbol (a/n) for odd positive n."""
    a %= n
    t = 1
    while a:
        while not a & 1:
            a >>= 1
            if n & 7 in (3, 5):
                t = -t
        a, n = n, a
        if a & 3 == 3 and n & 3 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0


def _mr(n, bases):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _is_prime(n):
    """Deterministic primality for n > 1 with no prime factor below 1000.

    The caller has already excluded perfect squares (the Lucas
    parameter search below has no D to find on a square; a bounded
    search with a Miller-Rabin fallback guards that anyway).
    """
    if n < 1018081:  # 1009^2: a composite would need two factors >= 1009
        return True
    if n < 25326001:
        return _mr(n, (2, 3, 5))
    if n < 3215031751:
        return _mr(n, (2, 3, 5, 7))
    if n < 2152302898747:
        return _mr(n, (2, 3, 5, 7, 11))
    if n < 3474749660383:
        return _mr(n, (2, 3, 5, 7, 11, 13))
    # Baillie-PSW: strong base-2 test, then strong Lucas test with
    # Selfridge parameters.  No composite below 2^64 passes both
    # (verified exhaustively), so this decides every n we can see,
    # and it beats seven pow() calls at these sizes.
    if not _mr(n, (2,)):
        return False
    D = 5
    while True:
        j = _jacobi(D, n)
        if j == -1:
            break
        if j == 0:
            return abs(D) == n
        D = -D - 2 if D > 0 else -D + 2
        if D > 999 or D < -999:  # only possible on a perfect square
            return _mr(n, _BASES_64)
    Q = (1 - D) // 4
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Lucas sequences U_d, V_d, Q^d (mod n), P = 1, binary method.
    U = 1
    V = 1
    Qk = Q
    for bit in bin(d)[3:]:
        U = U * V % n
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if bit == "1":
            u = U
            t = u + V
            if t & 1:
                t += n
            U = t // 2
            if U >= n:
                U -= n
            t = (D * u + V) % n
            if t & 1:
                t += n
            V = t // 2
            Qk = Qk * Q % n
    if U == 0 or V == 0:
        return True
    for _ in range(s - 1):
        V = (V * V - 2 * Qk) % n
        if V == 0:
            return True
        Qk = Qk * Qk % n
    return False


def _rho(n, state, cap):
    """Pollard-Brent search for a nontrivial factor of composite n.

    state is (c, y, r) at a block boundary, or None to start fresh.
    Returns (factor, None) on success, or (None, state) once the
    evaluation count passes cap (cap None means run to completion),
    so a caller can interleave other methods and resume exactly
    where this left off.  The batch product is accumulated eight
    differences at a time before reducing mod n.  The gcd batch
    grows with the Brent block (64 steps while the search is still
    short, 256 once it is clearly hard): a fixed large batch wastes
    overshoot steps past an early collision, a fixed small one pays
    needless gcds on a long search.
    """
    if state is None:
        c, y, r = 1, 2, 1
    else:
        c, y, r = state
    evals = 0
    while True:
        if cap is not None and evals >= cap:
            return None, (c, y, r)
        g = 1
        x = y
        rr = r
        while rr >= 16:
            y = (y * y + c) % n; y = (y * y + c) % n
            y = (y * y + c) % n; y = (y * y + c) % n
            y = (y * y + c) % n; y = (y * y + c) % n
            y = (y * y + c) % n; y = (y * y + c) % n
            y = (y * y + c) % n; y = (y * y + c) % n
            y = (y * y + c) % n; y = (y * y + c) % n
            y = (y * y + c) % n; y = (y * y + c) % n
            y = (y * y + c) % n; y = (y * y + c) % n
            rr -= 16
        while rr:
            y = (y * y + c) % n
            rr -= 1
        evals += r
        batch = 64 if r < 8192 else 256
        k = 0
        while k < r and g == 1:
            ys = y
            q = 1
            ll = batch if batch < r - k else r - k
            evals += ll
            while ll >= 8:
                y = (y * y + c) % n; d = x - y
                y = (y * y + c) % n; d *= x - y
                y = (y * y + c) % n; d *= x - y
                y = (y * y + c) % n; d *= x - y
                y = (y * y + c) % n; d *= x - y
                y = (y * y + c) % n; d *= x - y
                y = (y * y + c) % n; d *= x - y
                y = (y * y + c) % n; q = q * d * (x - y) % n
                ll -= 8
            while ll:
                y = (y * y + c) % n
                q = q * (x - y) % n
                ll -= 1
            g = gcd(q, n)
            k += batch
        r <<= 1
        if g == 1:
            continue
        if g != n:
            return g, None
        # The batch caught every factor at once: replay it step by step.
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        if g != n:
            return g, None
        # Degenerate polynomial for this n; retry deterministically.
        c += 1
        y += 1
        r = 1


def _p_minus_1(n, a, exponent):
    """One Pollard p-1 chunk: returns (factor or None, a**exponent mod n).

    Wins when p-1 is smooth enough to divide the accumulated exponent
    (a product of prime powers); the exponentiation itself is one
    C-level pow.  A gcd of n means every factor was smooth at once,
    which gives no split, so it is reported as a miss.
    """
    a = pow(a, exponent, n)
    g = gcd(a - 1, n)
    if 1 < g < n:
        return g, a
    return None, a


def _p_plus_1(n, exponent):
    """Williams p+1 stage with the same exponent: a Lucas V-chain.

    With Jacobi(P^2-4, n) = -1, V_exponent - 2 is divisible by any
    prime factor p for which p+1 divides the exponent (and by the
    complementary factor when its p-1 does), so this covers the
    smoothness cases Pollard p-1 misses, at a few Python-level
    multiplications per exponent bit.
    """
    P = 3
    while _jacobi(P * P - 4, n) != -1:
        P += 1
        if P > 999:  # practically unreachable; let rho finish it
            return None
    v = P
    w = (P * P - 2) % n
    for bit in bin(exponent)[3:]:
        if bit == "0":
            w = (v * w - P) % n
            v = (v * v - 2) % n
        else:
            v = (v * w - P) % n
            w = (w * w - 2) % n
    g = gcd(v - 2, n)
    if 1 < g < n:
        return g
    return None


def _split(n):
    """A nontrivial factor of composite n with no factor below 10000
    (or with every factor below 10000, when the mid primorial gcd
    came back as n itself and rho is guaranteed a short search)."""
    if n < 1 << 44:
        # Smallest factor <= 2^22: rho alone is cheaper than any
        # smoothness stage.
        return _rho(n, None, None)[0]
    # Interleave capped rho with chunked Pollard p-1 stages (the
    # exponent grows lcm(1..2000) -> lcm(1..5000) -> lcm(1..10000),
    # with a gcd after each chunk, so an early smoothness win never
    # pays for the deeper exponent) and one Williams p+1 stage.
    # Caps are sized so a stage only runs once rho has ruled out the
    # factor sizes it would finish cheaper on its own.
    schedule = (
        (_RHO_CAP1, _LCM_2000),
        (_RHO_CAP2, _LCM_RATIO),
        (_RHO_CAP3, _LCM_RATIO2),
    )
    state = None
    a = 2
    for i, (cap, exponent) in enumerate(schedule):
        d, state = _rho(n, state, cap)
        if d:
            return d
        d, a = _p_minus_1(n, a, exponent)
        if d:
            return d
        if i == 0 and n >= 1 << 59:
            d = _p_plus_1(n, _LCM_2000)
            if d:
                return d
    return _rho(n, state, None)[0]


def _factor_residual(n, out):
    """Append the prime factors of n > 1 (no factor below 1000) to out."""
    r = isqrt(n)
    if r * r == n:
        _factor_residual(r, out)
        _factor_residual(r, out)
        return
    if _is_prime(n):
        out.append(n)
        return
    if n > 1000000000000:
        # Perfect cube (prime cubes are a named test kind; rho would
        # need ~sqrt(p) steps).  The float root is only a starting
        # point; the adjustment loops make the check exact.
        c = round(n ** (1 / 3))
        while c * c * c < n:
            c += 1
        while c * c * c > n:
            c -= 1
        if c * c * c == n:
            _factor_residual(c, out)
            _factor_residual(c, out)
            _factor_residual(c, out)
            return
    # A few Fermat steps catch deliberately close prime pairs (the
    # brief's own example is one) for nearly free next to a rho run.
    # Below 1e8 both factors would be under the mid primorial's
    # reach anyway, so the steps are skipped there.
    a = r + 1
    for _ in range(8 if n > 100000000 else 0):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2 and a - b > 1:
            _factor_residual(a - b, out)
            _factor_residual(a + b, out)
            return
        a += 1
    # One C-level gcd catches any factor in [1009, 10000].  Splitting
    # n into g and n//g is safe even when g bundles several distinct
    # mid-size primes: both parts recurse, and a part whose factors
    # are all mid-size simply falls through to rho below.
    g = gcd(n, _PRIMORIAL_MID)
    if 1 < g < n:
        _factor_residual(g, out)
        _factor_residual(n // g, out)
        return
    d = _split(n)
    _factor_residual(d, out)
    _factor_residual(n // d, out)


def factor(n):
    """Prime factors of n >= 2 in non-decreasing order."""
    out = []
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        if not n & 1:
            # Trailing zeros count the 2s in one step (smooth inputs
            # can carry dozens of them).
            tz = (n & -n).bit_length() - 1
            out.extend([2] * tz)
            n >>= tz
            g //= 2
        for p in _PRIMES[1:]:
            if p * p > g:
                break
            if g % p == 0:
                while n % p == 0:
                    n //= p
                    out.append(p)
                g //= p
                if g == 1:
                    break
        if g > 1:
            # What remains of the squarefree gcd is a single prime.
            while n % g == 0:
                n //= g
                out.append(g)
    if n > 1:
        _factor_residual(n, out)
    out.sort()
    return out


def main():
    in_name = None
    try:
        for name in os.listdir("/input"):
            if name.endswith(".in"):
                in_name = name
                break
    except OSError:
        pass
    if in_name is not None:
        with open("/input/" + in_name, "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, factor(x)))
            cache[x] = line
        lines.append(line)
    text = "\n".join(lines) + "\n"
    if in_name is not None:
        out_path = "/output/" + in_name[:-3] + ".out"
        try:
            with open(out_path, "w") as fh:
                fh.write(text)
        except FileNotFoundError:
            os.makedirs("/output", exist_ok=True)
            with open(out_path, "w") as fh:
                fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
