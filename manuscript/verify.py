from fractions import Fraction
from itertools import product


def check(actual, expected):
    if actual != expected:
        raise ValueError(f'{actual!r} != {expected!r}')


def transpose(matrix):
    return list(map(list, zip(*matrix)))


def multiply(left, right):
    return [[sum(a * b for a, b in zip(row, col)) for col in zip(*right)] for row in left]


def trace(matrix):
    return sum(row[index] for index, row in enumerate(matrix))


basis = list(product(range(4), repeat=2))
cycle = [(1, 2), (2, 3), (3, 1)]
index_of = {label: index for index, label in enumerate(basis)}
diagonal = [(index, index) for index in range(1, 4)]
numerator = [[0] * 16 for _ in basis]
numerator[0][0] = 189
for left, right in product(diagonal, repeat=2):
    numerator[index_of[left]][index_of[right]] = 2
for edge in cycle:
    numerator[index_of[edge]][index_of[edge]] = 4
    numerator[index_of[edge[::-1]]][index_of[edge[::-1]]] = 1


def entry(left, right):
    return numerator[index_of[left]][index_of[right]]


partial = [[entry((i, l), (k, j)) for k, l in basis] for i, j in basis]
realign = [[entry((i, j), (k, l)) for j, l in basis] for i, k in basis]
state_rows = [[13 * (label == (0, 0)), 4 * (label == (0, 0)), 2 * (label == (0, 0)),
               int(label in diagonal), int(label in diagonal),
               *[2 * (label == edge) for edge in cycle],
               *[int(label == edge[::-1]) for edge in cycle]] for label in basis]
partial_rows = [[13 * (label == (0, 0)), 4 * (label == (0, 0)), 2 * (label == (0, 0)),
                 *[int(label == diag) for diag in diagonal] * 2,
                 *[2 * (label == edge) + (label == edge[::-1]) for edge in cycle]] for label in basis]
check(trace(numerator), 210)
check(multiply(state_rows, transpose(state_rows)), numerator)
check(multiply(partial_rows, transpose(partial_rows)), partial)

gram = multiply(realign, transpose(realign))
eigenvectors = []
for row in basis:
    if row not in diagonal:
        eigenvalue = 189**2 if row == (0, 0) else (4 if all(row) else 0)
        eigenvectors.append(([int(label == row) for label in basis], eigenvalue))
for support, eigenvalue in [((1, 1, 1), 49), ((1, -1, 0), 7), ((1, 1, -2), 7)]:
    eigenvectors.append(([support[diagonal.index(label)] if label in diagonal else 0
                          for label in basis], eigenvalue))
check(len(eigenvectors), 16)
for number, (vector, eigenvalue) in enumerate(eigenvectors):
    check(multiply(gram, [[value] for value in vector]), [[eigenvalue * value] for value in vector])
    check(sum(value**2 for value in vector) > 0, True)
    for previous, _ in eigenvectors[:number]:
        check(sum(a * b for a, b in zip(vector, previous)), 0)

weak = []
power = realign
for order in range(1, 4):
    weak.append(Fraction(trace(power), 210**order))
    if order < 3:
        power = multiply(power, realign)
check(weak, [Fraction(69, 70), Fraction(11927, 14700), Fraction(56264, 77175)])
w_one, w_two, w_three = weak
singular_squares = [eigenvalue for _, eigenvalue in eigenvectors]
check(sorted(singular_squares), sorted([189**2, 49, 7, 7] + [4] * 6 + [0] * 6))
r_two = Fraction(sum(singular_squares), 210**2)
r_one_constant, r_one_radical = Fraction(189 + 7 + 6 * 2, 210), Fraction(2, 210)
r_three_constant = Fraction(189**3 + 7**3 + 6 * 2**3, 210**3)
r_three_radical = Fraction(2 * 7, 210**3)
weak_term = w_one**3 - 3 * w_one * w_two + 2 * w_three
check(weak_term, Fraction(25517, 1543500))
constant = 3 * r_one_constant * r_two - 2 * r_three_constant + abs(weak_term)
radical = 3 * r_one_radical * r_two - 2 * r_three_radical
check((constant, radical), (Fraction(4496987, 4630500), Fraction(107410, 4630500)))
check(7 > Fraction(5, 2)**2 and radical > 0 and constant + radical * Fraction(5, 2) > 1, True)
second = r_two + abs(w_two - w_one**2)
relaxed = (3 * w_one - 2) * r_two + abs(weak_term)
check((second, relaxed), (Fraction(1191, 1225), Fraction(245017, 308700)))
check(second < 1 and relaxed < 1, True)
print('16-by-16 witness: trace one and both Gram identities hold.')
print('Realignment Gram: 16 orthogonal eigenvectors with exact eigenvalues.')
print('(D17): (4496987 + 107410 sqrt(7))/4630500 > 1.')
print('(29): 1191/1225 < 1; (D18): 245017/308700 < 1 for this witness.')
