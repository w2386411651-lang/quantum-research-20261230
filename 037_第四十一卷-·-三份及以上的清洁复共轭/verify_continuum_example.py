"""Exact certificates for one-slot, zero-error block identification.

Run 'python -B verify_continuum_example.py'.  Standard library only.
All certificate entries below are integers. No numerical SDP solver
is needed for verification. See capacity-continuum-example.md.
"""
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter


# A positive certificate begins with its denominator, followed by numerators
# in the order given by variables(). An idle external answer is appended
# implicitly for the two rows of IDLE.
YES2 = {
    (4,) + (1,)*7: [100, 7, 3, 39, 11, 87, -23],
    (3, 3, 3, 1, 1): [100000, 19741, 3963, 132461, 18731, 22290, -9102],
    (5,) + (1,)*7: [10000, 686, 254, 3993, 1103, 8601, -2304],
    (6, 5, 2): [1000, 213, 87, 27, 1458, 487, 137, 443, 346, 784, -52, -226, -166],
    (6, 6, 1): [1000, 366, 25, 2833, 136, 270, -138],
    (27,) + (1,)*6: [10000000, 1053658, 2837, 5370630, 42022, 9399940, -3156189],
    (4, 4, 4): [36, 1, 4, 9],
}

IDLE = {
    (4, 1, 1): [1000, 555, 107, 1524, 784, 62, 46],
    (1,)*5: [100, 14, 53],
}

YES3 = {
    (5,) + (1,)*16: [100000, 1365, 2010, 20501, 15779, 90402, -15256, 10031, 14721, 4295, 6146, -8971, -27180],
    (4, 4) + (1,)*13: [10000, 173, 168, 2513, 1648, 4241, -1107, 1250, 1410, 516, 631, 631, -1708, -2473],
    (4, 3) + (1,)*14: [
        1000000, 14726, 66166, 32360, 233897, 638635, 229344, 775688, 936997, -76454, -120012,
        -100248, 113724, 520364, 264232, 47142, 215964, 112210, -222894, -146523, -229249, -145721,
        -248790, -246041],
    (6,) + (1,)*16: [100000, 1338, 1593, 20679, 12421, 90932, -15815, 10198, 11817, 4262, 4844, -9590, -27498],
    (5, 5) + (1,)*12: [10000, 168, 157, 2748, 1500, 3848, -1076, 1327, 1173, 563, 559, 483, -1561, -2530],
    (5, 4, 4) + (1,)*9: [
        10000, 232, 213, 302, 3648, 1936, 2855, 4075, 8137, -920, -1117, -130, 1783, 1680, 2422, 739,
        708, 708, 1024, -1894, -1694, -2402, -1766, -2448, -2040],
    (4, 4, 4, 4, 4, 1, 1): [10000, 1066, 89, 16010, 873, 1543, -818, 7824, 709, 3118, 298, 298, -2030, -2122],
}

# Negative certificates concatenate upper triangles (in row-major order).
# The matching affine matrices are emitted in order by pencil().
NO2 = {
    (3, 2, 2, 2, 2): [
        2080, 11598, 3162, 19766, 7334, 2277, 7334, 2898, 36448, 13562, 5568, 3617, 2333, 1505,
        22242, 14348, 9257, 2289, 2670, 3125],
    (3, 3, 2, 2, 1): [
        273930, 162923, -73758, 129286, 94389, 87945, 241513, 466127, 491540, 87945, 653160, 954733,
        805904, 241513, 954733, 1551297, 94389, 260243, 461526, 1165402, 1841125, 2989753, 88622,
        56060, 35463, 721328, 456182, 288500, 1, 0, 1, 1243523, 1438456, 1664139],
    (3, 3, 3, 3): [1134, 7706, 18083, 42440, 2012, 2011, 2012, 22835, 22345, 21867],
    (4, 3, 3, 2): [
        2799, 2315, 633, 613, 2195, 3075, 2198, 5574, 2377, 3075, 8810, 7581, 3626, 2198, 7581, 4588,
        3491, 7305, 5565, 20728, 14760, 11692, 1966, 1295, 900, 103, 42, 18, 26686, 11875, 5865,
        7643, 7103, 6603],
    (4, 4, 2, 2): [
        19403, 32999, 14014, 36229, 61172, 63115, 61172, 129429, 77101, 149272, 301485, 14888, 8820,
        5226, 56374, 32051, 18223, 39297, -11997, 3663, 188999, 184051, 179233],
    (4, 4, 3, 1): [
        20021, 15355, 727, 2925, 8549, 6492, 17181, 15187, 18725, 6492, 18876, 52211, 76576, 17181,
        52211, 141296, 8549, 15085, 41819, 41269, 109865, 300749, 32663, 22393, 15359, 89172, -28158,
        8892, 197730, 187612, 178477],
    (5, 4, 4): [
        1764, 7254, 2583, 11385, 8769, 3764, 8769, 3893, 25695, 15040, 10812, 3844, -1592, 660,
        16357, 15901, 15459, 5744, 6918, 8653],
    (5, 5, 3): [
        1402, 1216, 1435, 1522, 4116, 5741, 4116, 12218, 3244, 9408, 27472, 2245, 1722, 1323, 15162,
        -4661, 1434, 24720, 19915, 16045],
    (6, 4, 3): [
        2561619, 3770682, 1093654, -895487, 2348602, 1389819, 5074351, 4833901, -1194396, 1389819,
        3022188, 6814369, 9698332, 5074351, 6814369, 5144054, 5175670, 6051578, 8613983, 8397222,
        11135610, 19225485, 4273658, 2827069, 1870136, 7826292, 5375034, 3691530, 17036633, 14081430,
        11638842],
    (6, 5, 1, 1): [
        246214, 99408, 186311, -35805, 86119, 163306, 321501, 576348, -181569, 163306, 374253,
        816004, 933696, 321501, 816004, 477448, 219524, 514211, 567258, 1246655, 1330493, 1809646,
        196138, 133405, 90737, 1218499, 872402, 624609, 1683487, 1332198, 1055040],
    (6, 6, 2): [
        1021, 1518, -30, 651, 1997, 5864, 1997, 11677, 1029, 4839, 26061, 520, 377, 274, 20801,
        -5646, 1533, 23599, 20030, 17784],
    (7, 7): [7415, 49858, 118026, 279399, 170280, -70522, 29207, 235469, 231894, 228375],
    (28, 3, 3): [
        24411, 967684, -791203, -207186, 217221, 686149, 217221, 101859, 102638, 293935, 2049806,
        228806, 180489, 142376, 163958, 129335, 102024, 4729918, 1947948, 802235],
    (28, 2, 2, 2): [
        2435, 95998, -78516, -20598, 21610, 68127, 21610, 10208, 10226, 29326, 205425, 26817, 21167,
        16708, 12234, 9656, 7622, 474016, 195216, 80397],
}

NO3 = {
    (3, 2, 2, 2, 2, 2, 2, 2, 2, 2): [
        397, 2390, -402, 6190, 803, 786, 803, 384, 20802, 3415, 669, 19907, 10545, 5587, 7678, 4067,
        2155, 473, 285, 173, 5902, 622, 9817, 1425, 275, 1425, 221, 17079, 2536, 437, 1142, 912, 730,
        7889, 6349, 5111, 203, 215, 228],
    (3, 3, 3, 2, 2, 2, 2, 2, 2): [
        5752, 29511, -9545, 46502, 21909, 24106, 21909, 29198, 138237, 98311, 78905, 116178, 62043,
        33152, 56055, 29691, 15727, 37726, 20294, 10917, 54677, 29412, 15822, 34927, 21719, 59169,
        43628, 21386, 43628, 34978, 106181, 80581, 63415, 8844, 7263, 5966, 48395, 39749, 32649, 1,
        0, 1, 19960, 28437, 41520],
    (3, 3, 3, 3, 3, 2, 2, 2): [
        501, 2129, -1178, 1576, 1492, 3366, 1492, 6058, 3234, 7086, 18550, 1943, 1030, 547, 1168,
        628, 339, 10779, 6008, 3349, 11634, 6484, 3615, 683, 1566, 1235, 3058, 4062, 3058, 7779,
        2344, 5901, 14948, 268, 203, 155, 1197, 906, 687, 1, 0, 1, 6127, 7168, 8391],
    (3, 3, 3, 3, 3, 3, 3): [
        30325, 190278, 643549, 2176592, 1400512, 773779, 427511, 1374238, 759263, 419491, 471844,
        915178, 1775757, 1, 0, 1, 763678, 860579, 969776],
    (4, 2, 2, 2, 2, 2, 2, 2, 2, 1): [
        47327, 24716, -5961, -3609, 10956, 31120, 6636, 317476, -70834, 31120, 643030, 103287,
        118366, 6636, 103287, 71372, 10956, 123266, 29185, 2020650, 466028, 127623, 1770553, 985764,
        548830, 704955, 391856, 217817, 104495, 56251, 30281, 13395, 23660, 8128, 8843, 54780, 14764,
        560482, 134969, 54780, 956443, 238256, 35827, 14764, 238256, 57460, 8843, 101554, 25720,
        1658205, 410429, 103422, 107335, 87556, 71422, 752674, 614207, 501215, 16720, 45962, 126420],
    (4, 3, 3, 3, 3, 3, 3): [
        412, 1992, -524, 5471, 965, 1003, 965, 586, 21718, 4982, 1284, 14192, 7382, 3841, 17042,
        8865, 4612, 1186, 698, 411, 3395, 664, 6621, 1629, 452, 1629, 314, 13295, 3145, 813, 1, 0, 1,
        6784, 6674, 6567, 562, 499, 444],
    (4, 4, 3, 3, 3, 3, 2): [
        61303, 58991, 11766, -27552, 31795, 64995, 29505, 346857, -137447, 64995, 487738, 184206,
        274678, 29505, 184206, 248454, 50300, 237996, 150926, 1477112, 897401, 631853, 33333, 18505,
        10274, 844359, 466700, 257959, 945626, 522674, 288897, 115950, 64105, 35442, 577934, 319294,
        176403, 41047, 16237, 29941, 24825, 81232, 59445, 316063, 140991, 81232, 562249, 325197,
        116290, 59445, 325197, 208458, 35663, 182502, 116021, 1123581, 675283, 424505, 8400, 10839,
        13987, 1, 0, 1, 559521, 561332, 563166, 88543, -31804, 11424, 194168, 247852, 316381],
    (4, 4, 4, 4, 2, 2, 2): [
        45234, 195143, -110764, 141991, 133685, 303392, 133685, 575020, 294504, 677215, 1853083,
        146498, 81256, 45070, 128472, 71258, 39524, 761443, 420165, 231848, 1554724, 857898, 473389,
        43466, 112320, 91327, 246005, 308509, 246005, 666192, 197420, 533288, 1445201, 33804, 28131,
        23411, 93645, 77962, 64907, 1, 0, 1, 497754, 779010, 1219565],
    (4, 4, 4, 4, 3, 3): [
        4474, 19401, -10773, 14096, 13646, 30685, 13646, 57527, 28919, 66453, 181441, 10327, 5832,
        3294, 15920, 8991, 5079, 75224, 40665, 21984, 152836, 83249, 45346, 4653, 12181, 9543, 25827,
        33581, 25827, 70224, 19999, 54256, 147483, 43, 36, 31, 12335, 10419, 8802, 1, 0, 1, 44740,
        77258, 133413],
    (5, 3, 3, 3, 3, 3, 2): [
        5193, 7737, -2427, -2367, 2882, 5223, 1802, 28471, -1838, 5223, 59510, 15118, 11141, 1802,
        15118, 8748, 3580, 22622, 7535, 188379, 59051, 21403, 1293, 698, 378, 119903, 65489, 35770,
        116043, 63380, 34617, 21118, 12655, 7584, 2089, 4241, 1399, 1957, 9464, 3202, 41868, 9667,
        9464, 76064, 24786, 6069, 3202, 24786, 6090, 2931, 19515, 6083, 152875, 46075, 15245, 966,
        974, 984, 1, 0, 1, 78335, 76811, 75317, 5512, 9155, 15208],
    (5, 4, 3, 2, 2, 2, 2, 2): [
        84812, 490193, -45443, -128909, -60572, 529119, 85878, 90296, 148184, 200554, -42565, -33032,
        85878, 103659, 28946, 39885, 203628, 54326, 90296, 28946, 125083, 85307, 139458, 148184,
        39885, 85307, 127976, 1435026, 404816, 519303, 649615, 150662, 158367, 194400, 235922,
        264039, 331123, 1044317, 579798, 321901, 587763, 326110, 180937, 82844, 47003, 26669, 194995,
        110839, 63004, 399800, 203147, 103224, 299929, 78708, 112135, 107513, 542136, 164587, 202432,
        255697, 32151, 36906, 37222, 164587, 52695, 65852, 77107, 59250, 24666, 202432, 65852, 73755,
        109973, 99081, 255697, 77107, 109973, 86639, 1062016, 326176, 413132, 472090, 101974, 127666,
        148082, 165896, 177547, 233632, 136987, 108963, 86673, 516599, 410917, 326856, 43279, 49279,
        56113, 65752, 92141, 129123, 108307, 146994, 199560],
    (5, 4, 3, 3, 3, 2, 2): [
        91185, 292063, -108317, -46462, -29169, 159581, 102636, 42135, 60272, 532492, -100007,
        -83110, 102636, 484454, 96016, 135694, 220004, 25587, 42135, 96016, 135452, 83389, 195386,
        60272, 135694, 83389, 154460, 268375, 516228, 224934, 278338, 1246783, 505359, 627738,
        255842, 284988, 366600, 90316, 51270, 29106, 101334, 57525, 32657, 622489, 345428, 191683,
        753453, 416901, 230681, 222540, 120390, 65130, 400950, 212140, 112243, 55084, 94489, 42041,
        45846, 91851, 197125, 84176, 106119, 238512, 97981, 105816, 197125, 454411, 193997, 241510,
        62660, 31415, 84176, 193997, 77854, 114804, 93719, 106119, 241510, 114804, 106828, 180575,
        404883, 176451, 210327, 922152, 401394, 478287, 177979, 202060, 260911, 23411, 19028, 15467,
        85750, 69696, 56649, 1, 0, 1, 496013, 467741, 441082, 75131, 100125, 133436, 86944, 154083,
        273228],
    (5, 4, 3, 3, 3, 3, 1): [
        697024, 364565, -81263, -41602, -38307, 161922, 310345, 89027, 136480, 4484379, -1205702,
        -727472, 310345, 5725233, 923188, 1409209, 1748157, 214924, 89027, 923188, 1071883, 630942,
        1416085, 136480, 1409209, 630942, 1158083, 161922, 1333895, 432029, 546601, 16715328,
        5147002, 6431779, 1971509, 2171028, 2805281, 9618590, 5317797, 2940033, 10227164, 5672299,
        3146032, 1579424, 899626, 512420, 3172971, 1647198, 855118, 205914, 163878, 65828, 55074,
        127092, 474223, 154856, 191553, 3168351, 1019676, 1079317, 474223, 6140975, 1942864, 2488527,
        411127, 235090, 154856, 1942864, 574684, 866033, 775745, 191553, 2488527, 866033, 787573,
        127092, 1034637, 334977, 402603, 12503782, 4002056, 4871379, 1320013, 1510790, 2041372, 1, 0,
        1, 6839739, 6362807, 5919142, 567605, 745329, 978721, 828907, 1253800, 1896492],
}


def variables(g, steps):
    """Coordinates of a two- or three-query certificate."""
    assert steps in (2, 3)
    I = range(len(g))
    yield from (("x", i) for i in I)
    yield from (("y", i) for i in I)
    yield from (("b", i) for i, (n, m) in enumerate(g) if n > 1)
    yield from (("z", i, j) for i in I for j in range(i))
    if steps == 3:
        yield from (("d", i) for i in I)
        yield from (("q", i) for i, (n, m) in enumerate(g) if m > 1)
        yield from (("r", i) for i, (n, m) in enumerate(g) if n > 1)
        yield from (("c", i, j) for i in I for j in I if i != j)


def box(name):
    if name[0] in ("x", "y", "d"):
        return 0, 4
    if name[0] in ("z", "c"):
        return -2, 2
    return 0, 1


def gram(B, X, d):
    I = range(len(d))
    return ([B[i] + X[i] for i in I] +
            [[X[j][i] for j in I] + [d[i] if i == j else F(0) for j in I] for i in I])


def layer(a, b, d):
    w = (a+b-d)/2
    return [[a, w], [w, b]]


def pencil(groups, steps, v, idle=False):
    """Generate affine constraints. The idle answer has x=y=0, b=1."""
    if idle:
        assert steps == 2
        g = groups + [(1, 1)]
    else:
        g = groups
    I = range(len(g))
    L = [n*m for n, m in g]
    x = [v.get(("x", i), F(0)) for i in I]
    y = [v.get(("y", i), F(0)) for i in I]
    b = [v["b", i] if n > 1 else F(1, m) for i, (n, m) in enumerate(g)]
    yield [[4-sum(L[i]**2*x[i] for i in I)]]
    B = [[1-(L[i]*x[i]+L[j]*x[j])/2 + (x[i] if i == j else 0)
          for j in I] for i in I]
    q = r = x
    if steps == 3:
        d = [v["d", i] for i in I]
        q = [v.get(("q", i), F(0)) for i in I]
        r = [v.get(("r", i), F(0)) for i in I]
        s = [1-(m-1)*q[i]-(L[i]-m)*r[i] for i, (n, m) in enumerate(g)]
        C = [[v["c", i, j] if i != j else (s[i]-B[i][i]-d[i])/2
              for j in I] for i in I]
        yield gram(B, C, d)
        for i, (n, m) in enumerate(g):
            if m > 1:
                yield layer(x[i], q[i], d[i])
            if n > 1:
                yield layer(x[i], r[i], d[i])
        B = [[B[i][j]+C[i][j]+C[j][i]+(d[i] if i == j else 0)
              for j in I] for i in I]
    X = [[((b[i]-y[i] if i == j else 0)-B[i][j])/2 for j in I] for i in I]
    for i in range(len(groups)):
        for j in range(i):
            X[i][j] += v["z", i, j]
            X[j][i] -= v["z", i, j]
        if idle:
            X[-1][i] = -B[-1][i]
            X[i][-1] = F(0)
    yield gram(B, X, y)
    for i, (n, m) in enumerate(g):
        if m > 1:
            yield layer(q[i], b[i], y[i])
        if n > 1:
            yield layer(r[i], (1-m*b[i])/(L[i]-m), y[i])


def psd(matrix):
    """Exact successive Schur complements. A zero pivot forces a zero row."""
    A = [list(map(F, row)) for row in matrix]
    assert all(len(row) == len(A) for row in A)
    assert A == [list(row) for row in zip(*A)]
    while A:
        t = A[0][0]
        if t < 0 or (not t and any(A[0])):
            return False
        if t:
            A = [[val-row[0]*a/t for val, a in zip(row[1:], A[0][1:])]
                 for row in A[1:]]
        else:
            A = [row[1:] for row in A[1:]]
    return True


def ungrouped_check(g, steps, v, matrices):
    """Lift a feasible path back to the original K independent blocks."""
    G = len(g)
    group = [i for i, (_, m) in enumerate(g) for _ in range(m)]
    I = range(len(group))

    def step(B, X, d):
        assert psd(gram(B, X, d))
        out = [[B[i][j]+X[i][j]+X[j][i]+(d[i] if i == j else 0)
                for j in I] for i in I]
        for i, t in enumerate(group):
            n = g[t][0]
            assert psd(layer(1-B[i][i], 1-out[i][i], (n-1)*d[i]))
            if n == 1:
                assert B[i][i] == out[i][i] == 1
        return out

    # The within-class zero-sum sector carries coefficient q in mI-J.
    q = [v.get(("x",t), F(0)) for t in range(G)]
    d = [g[t][1]*q[t] for t in group]
    X = [[-g[t][0]*d[j]/2 for j,t in enumerate(group)] for _ in I]
    B = step([[F(1) for _ in I] for _ in I], X, d)
    width = 1+sum(int(m>1)+int(n>1) for n,m in g)
    assert len(matrices) == 1+(steps-1)*width
    for j0 in range(steps-1):
        A = matrices[1+j0*width]
        dist = [A[i+G][i+G] for i in range(G)]
        if steps == 3 and j0 == 0:
            qnew = [v.get(("q", i), F(0)) for i in range(G)]
        else:
            qnew = [v.get(("b", i), F(1,m)) for i, (_,m) in enumerate(g)]
        cross = [(qnew[i]-q[i]-dist[i])/2 for i in range(G)]

        def lift(i, j, coeff, offset):
            a, b = group[i], group[j]
            value = A[a][b+offset]
            if a == b:
                value += coeff[a]*(g[a][1]*(i==j)-1)
            return value

        assert B == [[lift(i,j,q,0) for j in I] for i in I]
        X = [[lift(i,j,cross,G) for j in I] for i in I]
        B = step(B, X, [dist[t]*g[t][1] for t in group])
        q = qnew
    assert all(B[i][j] == 0 for i in I for j in I if i != j)


def certify_yes(part, steps, cert, idle=False):
    g = sorted(Counter(part).items())
    names = list(variables(g, steps))
    den, *nums = cert
    assert den > 0 and len(nums) == len(names)
    v = {name:F(a, den) for name, a in zip(names, nums)}
    for name, a in v.items():
        lo, hi = box(name)
        assert lo <= a <= hi
    matrices = list(pencil(g, steps, v, idle))
    for j, matrix in enumerate(matrices):
        assert psd(matrix), ("primal", part, steps, j)
    ungrouped_check(g + ([(1, 1)] if idle else []), steps, v, matrices)


def certify_no(part, steps, cert):
    g = sorted(Counter(part).items())
    names = list(variables(g, steps))
    zero = dict.fromkeys(names, F(0))
    weights = []
    entries = iter(cert)
    for k, M in enumerate(pencil(g, steps, zero)):
        n = len(M)
        W = [[0]*n for _ in M]
        for i in range(n):
            for j in range(i, n):
                W[i][j] = W[j][i] = next(entries)
        assert psd(W), ("dual", part, steps, k)
        weights.append(W)
    assert next(entries, None) is None

    def trace_at(v):
        matrices = list(pencil(g, steps, v))
        assert len(matrices) == len(weights)
        return sum(W[i][j]*M[i][j] for W, M in zip(weights, matrices)
                   for i in range(len(W)) for j in range(len(W)))

    const = trace_at(zero)
    upper = const
    for name in names:
        unit = zero.copy()
        unit[name] = F(1)
        slope = trace_at(unit)-const
        lo, hi = box(name)
        upper += max(lo*slope, hi*slope)
    assert upper < 0, ("not separated", part, steps, upper)
    return upper


def partitions(N, upper=None):
    if upper is None:
        upper = N
    if N == 0:
        yield ()
    for a in range(1, min(N, upper)+1):
        for tail in partitions(N-a, a):
            yield (a,)+tail


@lru_cache(maxsize=None)
def merge(target, source):
    """Can the entire blocks in source be grouped into target? Equal totals."""
    assert sum(target) == sum(source)
    if not source or source == target:
        return True
    if len(target) >= len(source) or target[0] < source[0]:
        return False
    block = source[0]
    for i, size in enumerate(target):
        if size < block:
            break
        if i and target[i-1] == size:
            continue
        rest = target[:i]+target[i+1:]
        if size > block:
            rest += (size-block,)
        if merge(tuple(sorted(rest, reverse=True)), source[1:]):
            return True
    return False


@lru_cache(maxsize=None)
def reduce_to(target, source):
    """Delete any number of addresses, then merge intact residual blocks."""
    if sum(target) > sum(source):
        return False
    if sum(target) == sum(source):
        return merge(target, source)
    for i, size in enumerate(source):
        if i and source[i-1] == size:
            continue
        rest = source[:i]+source[i+1:]
        if size > 1:
            rest += (size-1,)
        if reduce_to(target, tuple(sorted(rest, reverse=True))):
            return True
    return False


def at_most_two(p):
    """All sizes. Supply a nonincreasing tuple of positive integers."""
    N, A = sum(p), p[0]
    S = N-A
    if N <= 10:
        return True
    if N == 11:
        return A >= 4 or p[:3] == (3,3,3)
    if N == 12:
        return A >= 5 or p == (4,4,4)
    if N == 13:
        return A >= 7 or p in ((6,5,2), (6,6,1))
    return S <= 5 or (S == 6 and (A <= 27 or p[1] >= 4))


def at_most_three_small(p):
    N = sum(p)
    assert 1 <= N <= 22
    a,b,c,_,e = (p+(0,)*5)[:5]
    if N <= 20:
        return True
    if N == 21:
        return a >= 5 or (a == 4 and b >= 3)
    return a >= 6 or b >= 5 or (a == 5 and c >= 4) or e >= 4


def queries(part):
    """Exact for N <= 22. For larger N return None if Q >= 3."""
    p = tuple(sorted(part, reverse=True))
    assert p and all(isinstance(i, int) and i > 0 for i in p)
    if len(p) == 1:
        return 0
    if sum(p) <= 4 or (len(p) == 2 and p[1] <= 2):
        return 1
    if at_most_two(p):
        return 2
    if sum(p) <= 22:
        return 3 if at_most_three_small(p) else 4
    return None


def coverage():
    # Exact location by q standard rotations, with the initial address weight
    # attenuated.  Use pi < 22/7 and sin(x) <= x - x^3/6 + x^5/120.
    for q, last in ((2,10),(3,20),(4,22)):
        x = F(22, 7*(4*q+2))
        assert 0 < x < 1 and last*(x-x**3/6+x**5/120)**2 < 1

    for N in (11,12,13,14,21,22):
        yes = YES2 if N < 15 else YES3
        no = NO2 if N < 15 else NO3
        for part in partitions(N):
            if N in (13,14) and part[0] >= 7:
                continue  # general largest-block rules below
            accepted = at_most_two(part) if N < 15 else at_most_three_small(part)
            if accepted:
                assert any(merge(part, q) for q in yes if sum(q) == N), part
            else:
                assert any(reduce_to(q, part) for q in no), part

    # S = N-max. All S <= 5 use one idle answer and <= 5 singletons.
    # If S = 6 and A <= 27, restrict the first block in the 27+6 certificate.
    # For S = 6 and A >= 28, only the inequalities shown below matter.
    assert set(IDLE) == {(1,)*5, (4,1,1)}
    assert (27,)+(1,)*6 in YES2
    assert (28,3,3) in NO2 and (28,2,2,2) in NO2
    assert (7,7) in NO2
    for tail in partitions(6):
        if tail[0] >= 4:
            assert merge(tail, (4,1,1))
        else:
            assert merge((3,3), tail) or merge((2,2,2), tail)
    for A in range(7, 31):
        for S in range(1, 8):
            for tail in partitions(S):
                expected = S <= 5 or (S == 6 and (A <= 27 or tail[0] >= 4))
                assert expected == at_most_two((A,)+tail)

    assert queries((5,4,4,3,2,2,1,1)) == 3
    assert queries((5,4,3,3,3,2,1,1)) == 4
    assert queries((5,4,4,3,2,2,2)) == 3
    assert queries((5,4,3,3,3,2,2)) == 4
    assert queries((3,3,3,1,1)) == 2
    assert queries((3,3,2,2,1)) == 3
    print("N, all integer partitions by Q=0..4, strictly sub-half by Q=0..4")
    totals = [0, 0]
    for N in range(1,23):
        A, B = [0]*5, [0]*5
        for part in partitions(N):
            q = queries(part)
            assert q is not None
            A[q] += 1
            if 2*part[0] < N:
                B[q] += 1
        totals[0] += sum(A)
        totals[1] += sum(B)
        print(N, A, B)
    print("total", *totals)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for p, cert in IDLE.items():
        certify_yes(p, 2, cert, idle=True)
    for steps, yes, no in ((2, YES2, NO2), (3, YES3, NO3)):
        for p, cert in yes.items():
            certify_yes(p, steps, cert)
        caps = [(p, certify_no(p, steps, cert)) for p, cert in no.items()]
        print("steps", steps, "feasible", len(yes), "excluded", len(no),
              "largest separating bound", max(v for p,v in caps))
    coverage()
    print("PASS: exact rational witnesses, exclusions and partition coverage.")


if __name__ == "__main__":
    main()
