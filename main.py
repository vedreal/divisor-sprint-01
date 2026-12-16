"""Divisor Sum Sprint: sigma(X) for up to 128 integers X < 2^62.

Reads the single file in /input and writes /output/<id>.out
(falling back to stdin/stdout when /input does not exist, for local runs).

Method, in the order work is spent:
  1. Strip prime factors <= 97.  Three primorial gcds (C speed) say which
     small primes can divide X at all; only those are trial-divided out,
     with their exponents.  The factor 2 comes from the trailing-zero count.
  2. Perfect squares and cubes are taken apart with isqrt / a float cube
     root that is then verified exactly, so p^2, p^3, (pq)^2, p^4 ... never
     reach Pollard rho.  A few Fermat steps catch products of close primes.
  3. Deterministic Miller-Rabin: bases 2,7,61 below 4,759,123,141;
     2,3,5,7,11 below 1,152,302,898,747; otherwise the seven bases
     2, 325, 9375, 28178, 450775, 9780504, 1795265022, which decide every
     integer below 2^64.  Strong pseudoprimes and Carmichael numbers in the
     tests are therefore judged exactly.
  4. Remaining composites get Pollard rho in Brent's form, with the
     difference product accumulated unreduced over blocks of 32 and one
     gcd per block.  The polynomial is x^2 + 7 from y = 2 (not the
     x^2 + 1 from 2 that some test numbers are built to defeat); a failed
     run retries with the next constant.
  5. Rho first runs only up to phase r = 512, which peels off every
     composite with a modest factor.  A composite still standing is
     probably a product of two large primes, so it gets a Pollard p-1
     attempt in two stages, gcd(2^lcm(1..2000) - 1, n) and then, raising
     that result to lcm(1..8000)/lcm(1..2000), the 8000 stage: whenever
     p - 1 is 8000-smooth for a factor p (about 20% of 31-bit primes in
     simulation) the factor falls out of a couple of C-speed pows instead
     of after ~sqrt(p) rho steps.  If p-1 finds nothing, rho resumes
     exactly where it paused.
  6. sigma is the product over prime powers of (p^(e+1) - 1) / (p - 1),
     in exact Python integers.  Duplicate inputs are answered once.
"""

from math import gcd, isqrt
from os import listdir

# Odd primes <= 97 in three chunks, with each chunk's product (primorial).
_CHUNKS = (
    (6541380665835015, (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)),
    (42647023513, (47, 53, 59, 61, 67, 71)),
    (4132280413, (73, 79, 83, 89, 97)),
)

# Pollard p-1 exponents: lcm(1..2000), the ratio lcm(1..8000)/lcm(1..2000)
# used to extend the first stage, and lcm(1..4000) to separate the factors
# when both p-1 and q-1 are 8000-smooth but only one is 4000-smooth.
_P_MINUS_1_EXP = 0x29cc98f1d1fbce21a00e13ac869ef78b6a4b32f0b371ea76dde82725a850ddd0bbdb685b0958fd0a73c26f1c9831d4f6076216deab73d583ce51fe81211dbede765b6a3d624680e19cb123b58584f190ea85b0e4ea8cc33c11192ff3e2ef726ca135307e6e6fb3b3b44ec3eaea990eb4ba036149aabb72915304d4755161dd21b03198bc05d0b916de7a8c687328f07842fcaaab61af9a1d966b7d0b815d50ca3d560ced8259bb0dfde9c908d005b9dd4e5d9275052296d8c14c753cabbf52769242c2de26043e2c544e72862409c10a26c5f8bf19d93347099741b6bd43677ae51c73f18f509c613d574d168628e8a6ae2e49c797086aec2576833eee8655cd61bad27a55245fa436c63095cab87bf4afabc56c422563953f28f2cfa0e432da15780355bfc5a098ae55bb7d5becb4256005afe4fb4a96293d8e91342a17b34ffa12532ca6356ffde7dd57f6cba0a64d2f8f9752e2c4a5d24cab886f36a1318648054f2cb3ce5400
_P_MINUS_1_RATIO = 0x3916eb67ad9fea339489410623391ec3b1772cd63577a4ff9c84ba9bdff6c8e0a6aa2d9f1e762d42c777a9422f6c4b51b96e9b964a10ae2b8acb93da517dcab2f05d41d21d0edadcf1774dc57334be2a80e498b3a86c92949d2b20b0ab619f7a863310d112ec05656fd0ec9818f75bd9159066012ec9110f5c7a0d8e3d3f22add5af2713eaa921a9278b1f1a12ea745b60929d7d3926a4cf86e5e3c4a0647e3c896d7640013f4cc043cf5652e5e2c8a0a7d81b63a53ca9aa8606336660539522517ccf0a99b372c6282d0f15d7f7fe6450aee3727dd512b5b3005455e0a1bd97d10ca8d6248407ab55f95909b07a126f8684b6b5067c525b76328675a8d16dd9c8cda2c4311c5d01606814589e9481b972d3600655f585eacb348bc928f629d40c8ff152ce64ba7abddf33096d5f35826b56a40a900251ada82382ec0752fc318b4db466f27342be74fff6827b5a608e4f278cb1a1bb9ec571f45ca0758e5073f30ac98c1577c13772bea8672005850b6006ed1a869095ddc4152621e59aa2f8566323823d4951c40520a130ca4982f8501fc4c7d58cab130dc31166f0cb1369cd58926f9e8348f664c017f012b7e334abe905769b03be2037515e0a650d00b28da4477d4e913372e68714fdd875922fb3f7828d3d8b6a0a30b1d3ee902c7f693f5e8b221486f758da419318b4daa3e0a2916fb3b33f209978e7a374ab080b88e00136f5f31af3090a52a3b5f99942ccffb6fadfd72f206a1474a8338fa3385d01d9f52c2c2d11758edff9c904e8674bba90c552c65bc0e21cd3757aaa7e4a151f6010535e6bea9c9df38f2e39762ef2045075426a16d46152226368081e7bc8a4932b8b40105a8e0f0feec53137b98cba38a9d2d3daad931ef4175c9f4f362d343143a7cfc7421e08f0b052f23d074e1e68957a9cc83f6c70f97233c4d95ab91330b2c60127629590ed29e7e9c4074eed83c1d9e9b76b174cfcf6439db077017988d34881816e70279e69ff7c4995b850298380736103db39b214420c989a4d85ef4623576f06f8b1012513611d496c3112dd7dde930d3e710a25b0dc1efee5044099da23040966609e16d14d55d2152ee0429bef62129a642e95cb81f4e1f979b78b2cbc57735014562b9bb7afe2685d009fc07cacbb1819d4d0caea3596ce53a1f7d2c51d220763bf7e6d85634eab75873c8fea500f50f48495f0e7a62f1369849bf6a7e1e2a317aa29a014e9f92286ba79ed6505ea0fdd7535076a164c291e7850113facf571d5091c75fc6dd1dfb60f6e67e5087447c1a7051cdc7a362b7c539ba85e963351b0033277701d1d1e164cbc5298fedddd3a8681cdda74f3b9d3b1ea37f0c8599fc7968c646944f0cb3024c20be89b281c4543cb3ecad1594ccb528b41686918ebf6d538eba1e0c80a45ebcd78726e1c7530a9deb4ebeaf683cd094e3030e1ed41c0d67e028d82a79be11e94a90fe8e5e3f43d73e6e9ece621ff8e9ff6fac7ec85cf5d1bbda10042a17cc1ec868bb6902034
_P_MINUS_1_MID = 0xed266a665497208f0df2a0b99c0afcc56ab4ea7d05e0506afbb058c3072b2b3d33601d1a6f858fac05a3765c5591c6cfcf8927d49d812a045a18040ea5d9e3ca6b2d80efee5f0396b206eaac93f5a8fcd3b288fa8a8bdc85f66d7719904a27b055f7fe846c966b7362b20e5892f35ff909e123b0bbe0ef8f8550abfb795c7d9616e1e74046b7c2fc09be2794f77a9585197b9742ff471acbf5875a4038d295e0eeaff9b997ce74ff27a82c4912dfa9558e6d9df0038a32049d40acfebb369e2f405e1a8b0b992a2fb10dc6a6bb03e840b84b1e33b3cdc91574149ac7e4bcb1e105b3e9961be29ba6b19d0f79d86d7014850f1a2edd5f5a03d22b15a60a5c584f237566aef621be74c5b486d8a2bc6f16c1cfa70f3a51e05514e777ed8474ea8941fefda1e917e37299ae0d23423db772eeb62ce0d4d63835f32da6aa871758313756b02c819a83c3aa2b6c9e37f398a3840936277eb75408747f695199640f083d6067b6df5634558c701b2a7e916ccfbbfb4ae9354234811ed68d20f485c522785536005bdb09e5e32bdd13a9e9e5d661dc349515cf8fa532d334e1943cd2f4acf4d7b4a00cbe389279920b838fce2508a91f452de3345079811c00033369d26f2f77706b79cc17de52630a73ca4c764ad5c90f2c885b438b59f4ad6dd9fb12528b8d26eef95823629e1ce1d5bba60a769a98181eab94fb55bf3c72c05b8b3efeca77e4a77b3f9a22cf77c65be26ce0bac47255f1226b0cb81ff2df18e9dd5084eaa2d4d8dac0f249fccc0aafba0b90009761638b6a4073489f43973417028f9cd8a4809d6187739b24641f323ef09818c22bbfffb41073876dd0dc05e6859c5f388181601c6471d1a850928d8c940ac40f2b36305f0c1e2a5a35228d9bd660831683cc56f9e2e717eeb1ff19c276d7ddedefcdb2da7773a41ce983be22a8a00bc619693b75496a79b2233f6ccac639a63ecd0398c88c810dc65f3c25975bb6a979083c660d80aed79d7abe9c1b800


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64; n odd, no factor <= 97."""
    if n < 10201:  # 101^2: a composite with no factor <= 97 is at least this
        return True
    nm1 = n - 1
    s = (nm1 & -nm1).bit_length() - 1
    d = nm1 >> s
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 1152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        if a % n == 0:
            continue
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


def _rho(n, c, y, r, r_max):
    """Pollard-Brent on composite n, phases r, 2r, ... while r <= r_max.

    Returns (factor, c, y, r): factor is a proper divisor of n, or None if
    the phase cap was reached, in which case (c, y, r) is the exact state
    to resume from.  A run whose cycle closes without a factor retries
    with the next constant.
    """
    while True:
        g = 1
        while g == 1 and r <= r_max:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 32:
                    lim = 32
                q = 1
                for _ in range(lim):
                    y = (y * y + c) % n
                    q *= x - y
                g = gcd(q, n)
                k += 32
            r <<= 1
        if g == 1:
            return None, c, y, r
        if g == n:
            # The block held both factors (or a repeat): walk it singly.
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
            if g == n:
                c += 1
                y = 2
                r = 1
                continue
        return g, c, y, r


def _split(n):
    """A proper divisor of composite n (no factor <= 97, not a square/cube)."""
    d, c, y, r = _rho(n, 7, 2, 1, 512)
    if d is not None:
        return d
    # Still standing after the cheap rho phases: Pollard p-1, two stages.
    a = pow(2, _P_MINUS_1_EXP, n)
    d = gcd(a - 1, n)
    if d == 1:
        d = gcd(pow(a, _P_MINUS_1_RATIO, n) - 1, n)
        if d == n:
            # Both factors are 8000-smooth in p-1; the 4000 stage may
            # separate them.
            d = gcd(pow(2, _P_MINUS_1_MID, n) - 1, n)
    if 1 < d < n:
        return d
    d, c, y, r = _rho(n, c, y, r, 1 << 62)
    return d


def _sigmas(xs):
    """sigma(x) for each x in xs (2 <= x < 2^62), duplicates answered once."""
    uniq = list(dict.fromkeys(xs))
    owner_of = {x: i for i, x in enumerate(uniq)}
    factors = [dict() for _ in uniq]
    # Work nodes: (m, mult, owner) meaning m**mult still has to be factored
    # into factors[owner].  Every m is coprime to all primes <= 97.
    nodes = []
    for x in uniq:
        owner = owner_of[x]
        fac = factors[owner]
        m = x
        e = (m & -m).bit_length() - 1
        if e:
            fac[2] = e
            m >>= e
        for primorial, primes in _CHUNKS:
            if m == 1:
                break
            g = gcd(m, primorial)
            if g == 1:
                continue
            for p in primes:
                if g % p == 0:
                    e = 1
                    m //= p
                    while m % p == 0:
                        m //= p
                        e += 1
                    fac[p] = e
                    if m == 1:
                        break
        if m > 1:
            nodes.append((m, 1, owner))

    prime_cache = {}
    split_cache = {}
    while nodes:
        pool = []
        while nodes:
            m, mult, owner = nodes.pop()
            if m == 1:
                continue
            root = isqrt(m)
            if root * root == m:
                nodes.append((root, mult * 2, owner))
                continue
            # Cube check: float root, corrected and verified exactly.
            r = int(m ** (1.0 / 3.0))
            while (r + 1) * (r + 1) * (r + 1) <= m:
                r += 1
            while r * r * r > m:
                r -= 1
            if r * r * r == m:
                nodes.append((r, mult * 3, owner))
                continue
            prime = prime_cache.get(m)
            if prime is None:
                prime = _is_prime(m)
                prime_cache[m] = prime
            if prime:
                fac = factors[owner]
                fac[m] = fac.get(m, 0) + mult
                continue
            # A few Fermat steps: products of close primes split at once.
            if m > 1 << 50:
                split = None
                a = root
                for _ in range(16):
                    a += 1
                    t = a * a - m
                    s = isqrt(t)
                    if s * s == t and a > s + 1:
                        split = a - s
                        break
                if split is not None:
                    nodes.append((split, mult, owner))
                    nodes.append((m // split, mult, owner))
                    continue
            pool.append((m, mult, owner))
        for m, mult, owner in pool:
            d = split_cache.get(m)
            if d is None:
                d = _split(m)
                split_cache[m] = d
            nodes.append((d, mult, owner))
            nodes.append((m // d, mult, owner))

    out = {}
    for x in uniq:
        sigma = 1
        for p, e in factors[owner_of[x]].items():
            if e == 1:
                sigma *= p + 1
            else:
                sigma *= (pow(p, e + 1) - 1) // (p - 1)
        out[x] = sigma
    return [out[x] for x in xs]


def main():
    try:
        name = listdir("/input")[0]
    except (FileNotFoundError, NotADirectoryError, IndexError):
        import sys

        data = sys.stdin.buffer.read()
        xs = list(map(int, data.split()))[1:]
        sys.stdout.write("\n".join(map(str, _sigmas(xs))) + "\n")
        return
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    xs = list(map(int, data.split()))[1:]
    text = "\n".join(map(str, _sigmas(xs))) + "\n"
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write(text)


if __name__ == "__main__":
    main()
