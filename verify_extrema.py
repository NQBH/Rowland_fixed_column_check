"""Check prefix extrema, sharp local bounds and product equalities on small columns."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import comb, isqrt
from pathlib import Path
import platform


def weight(w, p, upper=False):
    result = Fraction(1)
    while w:
        w, digit = divmod(w, p)
        result *= 1 - (Fraction((p-1)*digit, p*p) if upper else Fraction(digit, p))
    return result


def check(condition, *data):
    if not condition:
        raise ArithmeticError(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=Path('results'))
    out = parser.parse_args().output_dir
    out.mkdir(exist_ok=True, parents=True)
    result = out / 'extrema.json'
    result.unlink(missing_ok=True)
    columns = cases = local_eq = cap_eq = lower_eq = upper_eq = sparse_eq = 0
    for m in range(2, 61):
        lower = delta = upper = Fraction(1)
        powers = []
        all_exact = True
        for p in range(2, m+1):
            if m % p or any(p % q == 0 for q in range(2, isqrt(p)+1)):
                continue
            columns += 1
            power, a = p, 1
            while m % (power*p) == 0:
                power *= p
                a += 1
            powers.append(a)
            block = 1
            while block*p <= m-1:
                block *= p
            period = power*block
            hits = [comb(v, m-1) % power != 0 for v in range(period)]
            total = sum(hits)
            seen = 0
            for y, hit in enumerate(hits, start=1):
                seen += hit
                deficit = y*total - period*seen
                maximum = (m-1)*total
                check(0 <= deficit <= maximum and
                      (deficit == 0) == (y == period) and
                      (deficit == maximum) == (y == m-1),
                      'prefix', m, p, y, deficit, maximum)
                cases += 1
            alpha = Fraction(total, period)
            k = m//power
            g = weight(k-1,p)
            phi = weight(k-1,p,True)
            hi = ((1-Fraction(1,p**(2*a-2)))*phi)/(p+1) + g/p**(2*a-1)
            w = k-1
            nz = 0
            while w:
                w, digit = divmod(w,p)
                nz += digit != 0
            sparse = a==2 and (k-1)%p==0 and nz==1
            exact = a==1 or k==1 or sparse
            sparse_eq += sparse
            all_exact &= exact
            lo = g/power + (Fraction(1,p)-Fraction(1,power))*weight(k,p)
            check(lo <= alpha <= hi and (alpha == hi) == exact and
                  (alpha == lo) == (a == 1 or (a,k) == (2,1)), 'bounds', m, p)
            weak = (1+Fraction(1,p**(2*a-1)))*weight(k-1,p,True)/(p+1)
            check(hi<=weak and (hi==weak)==(k==1),'second cap',m,p)
            local_eq += alpha == hi
            lower *= 1-hi
            delta *= 1-alpha
            upper *= 1-lo
            criterion = m == p
            if m > p:
                u, cutoff = m//p-1, power
                while u % p == 0:
                    u //= p
                    cutoff *= p
                criterion = (period-m)//p < cutoff
            cap = (p-1)*alpha + period*alpha*(1-p*alpha)
            check((m-1)*alpha <= cap and ((m-1)*alpha == cap) == criterion,
                  'intermediate cap',m,p,alpha,cap,criterion)
            cap_eq += criterion
        check(lower <= delta <= upper and (lower == delta) == all_exact
              and (delta == upper) == (max(powers) == 1 or powers == [2]),
              'products',m,lower,delta,upper)
        lower_eq += lower == delta
        upper_eq += delta == upper
    print('Equality totals',local_eq,cap_eq,lower_eq,upper_eq,sparse_eq)
    if (columns,cases,local_eq,cap_eq,lower_eq,upper_eq,sparse_eq) != (96,12058,84,60,47,40,4):
        raise ArithmeticError('Unexpected domain or equality totals')
    data = {'status':'passed', 'column_prime_pairs':columns, 'prefixes':cases,
            'columns':59, 'sparse_equalities':sparse_eq, 'local_upper_equalities':local_eq, 'cap_equalities':cap_eq,
            'product_lower_equalities':lower_eq, 'product_upper_equalities':upper_eq,
            'python':platform.python_version(),
            'script_sha256':sha256(Path(__file__).read_bytes()).hexdigest()}
    result.write_text(json.dumps(data, indent=2)+'\n', encoding='utf-8')
    print(f'Local extrema: {cases} prefixes in {columns} column-prime pairs. Product bounds: 59 columns.')


if __name__ == '__main__':
    main()
