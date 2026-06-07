import matplotlib.pyplot as plt
import math as mt

def reaction_forces(loads, udl, L):
    M1 = 0
    F = 0
    for seg in udl:
        x0, x1, wtotal = seg
        xmid = (x0 + x1) / 2
        M1 += wtotal * xmid
        F += wtotal
    for x in loads:
        P = loads[x]
        M1 += x * P
        F += P
    F2 = M1 / L
    F1 = F - F2
    return F1, F2

def sfd(loads, udl, L):
    SFD = []
    F1, _ = reaction_forces(loads, udl, L)
    V = F1
    for x in range(L):
        if x in loads:
            V -= loads[x]
        for seg in udl:
            x0, x1, wtotal = seg
            if x0 <= x < x1:
                V -= wtotal / (x1 - x0)
        SFD.append(V)
    return SFD

def bmd(loads, udl, L):
    BMD = [0]
    SFD = sfd(loads, udl, L)
    M = 0
    for i in range(L - 1):
        M += SFD[i]
        BMD.append(M)
    return BMD

def sfe(train, udl, L):
    train_length = max(train.keys()) - min(train.keys())
    if train_length == 0:
        return sfd(train, udl, L)
    env = sfd(train, udl, L)
    for _ in range(L - train_length):
        SFD = sfd(train, udl, L)
        train = {x + 1: load for x, load in train.items()}
        for i in range(len(SFD)):
            if SFD[i]**2 > env[i]**2:
                env[i] = SFD[i]
    return env

def bme(train, udl, L):
    train_length = max(train.keys()) - min(train.keys())
    if train_length == 0:
        return bmd(train, udl, L)
    env = bmd(train, udl, L)
    for _ in range(L - train_length):
        BMD = bmd(train, udl, L)
        train = {x + 1: load for x, load in train.items()}
        for i in range(len(BMD)):
            if BMD[i]**2 > env[i]**2:
                env[i] = BMD[i]
    return env

def area(crosssection):
    A = 0
    for r in crosssection[0]:
        b = r[1][0] - r[0][0]
        h = r[1][1] - r[0][1]
        A += b * h
    return A

def weight(crosssection, L):
    density = 0.00000701362  # N/mm^3
    return area(crosssection) * L * density

def ybar(crosssection):
    A = area(crosssection)
    if A == 0:
        return 0
    y = 0
    for r in crosssection[0]:
        b = r[1][0] - r[0][0]
        h = r[1][1] - r[0][1]
        yc = (r[0][1] + r[1][1]) / 2
        y += b * h * yc
    return y / A

def I_int(crosssection):
    y = ybar(crosssection)
    I = 0
    for r in crosssection[0]:
        b = r[1][0] - r[0][0]
        h = r[1][1] - r[0][1]
        yc = (r[0][1] + r[1][1]) / 2
        I += b * h * (y - yc)**2 + (b * h**3) / 12
    return I

def Q(crosssection, yline):
    y = ybar(crosssection)
    sub = []
    for r in crosssection[0]:
        x0 = r[0][0]; y0 = r[0][1]; x1 = r[1][0]; y1 = r[1][1]
        if y1 <= yline:
            sub.append([(x0, y0), (x1, y1)])
        elif y0 < yline < y1:
            sub.append([(x0, y0), (x1, yline)])
    if not sub:
        return 0
    csec = [sub, []]
    A = area(csec)
    if A == 0:
        return 0
    cent = ybar(csec)
    return abs(y - cent) * A

def flexural(train, udl, L, cross_support, cross_mid):
    BMD = bme(train.copy(), udl, L)
    i_max = max(range(len(BMD)), key=lambda i: abs(BMD[i]))
    Mabs = abs(BMD[i_max])
    cross_local = interp_crosssection_v(i_max, L, cross_support, cross_mid)
    y = ybar(cross_local)
    I = I_int(cross_local)
    ymax = max(r[1][1] for r in cross_local[0])
    tension = Mabs * y / I
    compression = Mabs * (ymax - y) / I
    return tension, compression

def mat_shear(train, udl, L, cross_support, cross_mid):
    SFE = sfe(train.copy(), udl, L)
    i_max = max(range(len(SFE)), key=lambda i: abs(SFE[i]))
    Vabs = abs(SFE[i_max])
    cross_local = interp_crosssection_v(i_max, L, cross_support, cross_mid)
    y = ybar(cross_local)
    Qmax = 0
    for r in cross_local[0]:
        Qmax = max(Qmax,
                   Q(cross_local, r[0][1]),
                   Q(cross_local, r[1][1]))
    Qmax = max(Qmax, Q(cross_local, y))
    b = 0
    for r in cross_local[0]:
        y1, y2 = r[0][1], r[1][1]
        if (y1 <= y <= y2) or (y2 <= y <= y1):
            b += abs(r[1][0] - r[0][0])
    shear_stress = Vabs * Qmax / (I_int(cross_local) * b)
    return shear_stress

def glue_shear(train, udl, L, cross_support, cross_mid):
    SFE = sfe(train.copy(), udl, L)
    i_max = max(range(len(SFE)), key=lambda i: abs(SFE[i]))
    Vabs = abs(SFE[i_max])
    cross_local = interp_crosssection_v(i_max, L, cross_support, cross_mid)
    Qmax = 0
    b = 0
    for g in cross_local[1]:
        Qg = Q(cross_local, g[0])
        if Qg > Qmax:
            Qmax = Qg
            b = g[1]
    shear_stress = Vabs * Qmax / (I_int(cross_local) * b)
    return shear_stress

def global_buckling(cross_support, cross_mid, L):
    crit = float("inf")
    for x in range(L):
        cs = interp_crosssection_v(x, L, cross_support, cross_mid)
        E = 4000  # MPa
        I = I_int(cs)
        A = area(cs)
        sigma_cr = (mt.pi**2 * E * I) / (L**2 * A)
        crit = min(crit, sigma_cr)
    return crit

def shear_buckling(train, udl, L, cross_support, cross_mid, diaphragms):
    SFE = sfe(train.copy(), udl, L)
    i_max = max(range(len(SFE)), key=lambda i: abs(SFE[i]))
    cross_local = interp_crosssection_v(i_max, L, cross_support, cross_mid)
    crit_shear = float("inf")
    a = L / (diaphragms - 1)
    for r in cross_local[0]:
        t = r[1][0] - r[0][0]
        h = r[1][1] - r[0][1]
        if t <= 0 or h <= 0:
            continue
        E = 4000
        nu = 0.2
        crit = (5 * E * (h**2 + a**2) * (mt.pi * t)**2) / (12 * (1 - nu**2) * (h * a)**2)
        crit_shear = min(crit_shear, crit)
    return crit_shear

def plate_buckling(train, udl, L, cross_support, cross_mid):
    BMD = bme(train.copy(), udl, L)
    i_max = max(range(len(BMD)), key=lambda i: abs(BMD[i]))
    Mabs = abs(BMD[i_max])
    cross_local = interp_crosssection_v(i_max, L, cross_support, cross_mid)
    y = ybar(cross_local)
    I = I_int(cross_local)
    # Case 1
    crit1 = float("inf"); h1 = 0
    for r in cross_local[0]:
        if r[2] == 1 and r[0][1] > y:
            t = r[1][1] - r[0][1]
            b = r[1][0] - r[0][0]
            if b > 0 and t > 0:
                E = 4000; nu = 0.2; k = 4
                crit = (k * E * mt.pi**2 * t**2) / (12 * (1 - nu**2) * b**2)
                if crit < crit1:
                    crit1 = crit
                    h1 = r[1][1]
    stress1 = Mabs * (h1 - y) / I if h1 != 0 else 0
    # Case 2
    crit2 = float("inf"); h2 = 0
    for r in cross_local[0]:
        if r[2] == 2 and r[0][1] > y:
            t = r[1][1] - r[0][1]
            b = r[1][0] - r[0][0]
            if b > 0 and t > 0:
                E = 4000; nu = 0.2; k = 0.425
                crit = (k * E * mt.pi**2 * t**2) / (12 * (1 - nu**2) * b**2)
                if crit < crit2:
                    crit2 = crit
                    h2 = r[1][1]
    stress2 = Mabs * (h2 - y) / I if h2 != 0 else 0
    # Case 3
    crit3 = float("inf"); h3 = 0
    for r in cross_local[0]:
        t = r[1][0] - r[0][0]
        if t <= 0:
            continue
        if r[0][1] > y:
            b = r[1][1] - r[0][1]
        elif r[1][1] > y:
            b = r[1][1] - y
        else:
            continue
        if b > 0:
            E = 4000; nu = 0.2; k = 6
            crit = (k * E * mt.pi**2 * t**2) / (12 * (1 - nu**2) * b**2)
            if crit < crit3:
                crit3 = crit
                h3 = r[1][1]
    stress3 = Mabs * (h3 - y) / I if h3 != 0 else 0
    return [crit1, stress1, crit2, stress2, crit3, stress3]

def interp_crosssection_v(x, L, cross_support, cross_mid):
    half = L / 2
    if x <= half:
        t = x / half
        cs0, cs1 = cross_support, cross_mid
    else:
        t = (x - half) / half
        cs0, cs1 = cross_mid, cross_support
    mat = []
    for r0, r1 in zip(cs0[0], cs1[0]):
        (x10, y10), (x11, y11), case = r0
        (_, y20), (_, y21), _ = r1
        y1 = y10 + t * (y20 - y10)
        y2 = y11 + t * (y21 - y11)
        mat.append([(x10, y1), (x11, y2), case])
    glue = []
    for g0, g1 in zip(cs0[1], cs1[1]):
        y0, b0 = g0
        y1, b1 = g1
        yg = y0 + t * (y1 - y0)
        bg = b0 + t * (b1 - b0)
        glue.append([yg, bg])
    return [mat, glue]

def graph(train, L, udl):
    SFE = sfe(train.copy(), udl, L)
    BME = bme(train.copy(), udl, L)
    plt.plot(range(len(SFE)), SFE, label='Shear Force Diagram', color='blue')
    plt.title('Shear Force Envelope Diagram')
    plt.xlabel('Position along beam (mm)')
    plt.ylabel('Shear Force (N)')
    plt.grid(True)
    plt.legend()
    plt.show()
    plt.plot(range(len(BME)), BME, label='Bending Moment Diagram', color='red')
    plt.title('Bending Moment Envelope Diagram')
    plt.xlabel('Position along beam (mm)')
    plt.ylabel('Bending Moment (Nmm)')
    plt.grid(True)
    plt.legend()
    plt.show()

def simulation(L, cross_support, cross_mid, diaphragms):
    udl = [[0, L + 1, weight(cross_support, L)]]
    n = 1
    if cross_support == cross_mid:
        print("Cross-section:")
        print(f"Area = {area(cross_mid)}")
        print(f"y bar = {ybar(cross_mid)}")
        print(f"I = {I_int(cross_mid)}")
        print(f"Q at centroid = {Q(cross_mid, ybar(cross_mid))}")
        for i in cross_mid[1]:
            print(f"Q at glue line = {Q(cross_mid, i[0])}")
        print("\n")
    else:
        print("Cross-section at the middle:")
        print(f"Area = {area(cross_mid)}")
        print(f"y bar = {ybar(cross_mid)}")
        print(f"I = {I_int(cross_mid)}")
        print(f"Q at centroid = {Q(cross_mid, ybar(cross_mid))}")
        for i in cross_mid[1]:
            print(f"Q at glue line = {Q(cross_mid, i[0])}")
        print("\n")
        print("Cross-section at the supports:")
        print(f"Area = {area(cross_support)}")
        print(f"y bar = {ybar(cross_support)}")
        print(f"I = {I_int(cross_support)}")
        print(f"Q at centroid = {Q(cross_support, ybar(cross_support))}")
        for i in cross_support[1]:
            print(f"Q at glue line = {Q(cross_support, i[0])}")
        print("\n")
    while True:
        if n == 1:
            load = {0:66.66666, 176:66.66666, 340:66.66666,
                    516:66.66666, 680:66.66666, 856:66.66666}
        elif n == 2:
            load = {0:67.5, 176:67.5, 340:67.5, 516:67.5,
                    680:91, 856:91}
        elif n == 3:
            load = {0:74.25, 176:74.25, 340:67.5, 516:67.5,
                    680:93.15, 856:93.15}
        else:
            for x in load:
                load[x] *= 1.05
        print(f"TEST {n}: total load = {sum(load.values()):.2f} N")
        failed = False
        tension, compression = flexural(load, udl, L, cross_support, cross_mid)
        t_abs = abs(tension)
        c_abs = abs(compression)
        print(f"Tension: {t_abs:.3f} MPa (crit 30) FOS = {30/t_abs:.2f}")
        print(f"Compression: {c_abs:.3f} MPa (crit 6) FOS = {6/c_abs:.2f}")
        if t_abs > 30 or c_abs > 6:
            print("FLEXURAL FAILURE")
            failed = True
        print("")
        ms = mat_shear(load, udl, L, cross_support, cross_mid)
        ms_abs = abs(ms)
        print(f"Matboard shear: {ms_abs:.3f} MPa (crit 4) FOS = {4/ms_abs:.2f}")
        if ms_abs > 4:
            print("MATBOARD SHEAR FAILURE")
            failed = True
        print("")
        gs = glue_shear(load, udl, L, cross_support, cross_mid)
        gs_abs = abs(gs)
        print(f"Glue shear: {gs_abs:.3f} MPa (crit 2) FOS = {2/gs_abs:.2f}")
        if gs_abs > 2:
            print("GLUE SHEAR FAILURE")
            failed = True
        print("")
        sb = shear_buckling(load, udl, L, cross_support, cross_mid, diaphragms)
        print(f"Shear buckling crit = {sb:.3f} MPa (demand = {ms_abs:.3f}) FOS = {sb/ms_abs:.2f}")
        if sb < ms_abs:
            print("SHEAR BUCKLING FAILURE")
            failed = True
        print("")
        pb = plate_buckling(load, udl, L, cross_support, cross_mid)
        print(f"Plate Case 1: stress={pb[1]:.3f}, crit={pb[0]:.3f}, FOS={pb[0]/pb[1] if pb[1]>0 else float('inf'):.2f}")
        print(f"Plate Case 2: stress={pb[3]:.3f}, crit={pb[2]:.3f}, FOS={pb[2]/pb[3] if pb[3]>0 else float('inf'):.2f}")
        print(f"Plate Case 3: stress={pb[5]:.3f}, crit={pb[4]:.3f}, FOS={pb[4]/pb[5] if pb[5]>0 else float('inf'):.2f}")
        if (pb[1] > pb[0]) or (pb[3] > pb[2]) or (pb[5] > pb[4]):
            print("PLATE BUCKLING FAILURE")
            failed = True
        print("")
        gb = global_buckling(cross_support, cross_mid, L)
        print(f"Global buckling crit = {gb:.3f} MPa (compression = {c_abs:.3f}) FOS = {gb/c_abs:.2f}")
        if gb < c_abs:
            print("GLOBAL BUCKLING FAILURE")
            failed = True
        print("")
        if failed:
            print("BRIDGE FAILS AT THIS LOAD")
            graph(load, L, udl)
            break
        else:
            print("SAFE at this load level")
        n += 1

if __name__ == "__main__":
    L = 1200  # mm
    print("Design 0:")
    cross_design0 = [[
        [(10,1.27), (11.27,75), 3],
        [(88.73,1.27),(90,75), 3],
        [(0,75), (10.635,76.27), 2],
        [(10.635,75),(89.365,76.27),1],
        [(89.365,75), (100,76.27), 2],
        [(10, 0), (90,1.27), 1]
    ],[
        [75,10],
    ]]
    diaphragms = 3
    simulation(L, cross_design0, cross_design0, diaphragms)

    print("Final Design:")
    cross_support = [[
        [(12.5,1.27), (15.04,78.73), 3],
        [(84.96,1.27),(87.5,78.73), 3],
        [(0,78.73), (13.77,80), 2],
        [(13.77,77.46),(86.23,80),1],
        [(86.23,78.73), (100,80), 2],
        [(12.5, 0), (87.5,1.27), 1]
    ],[
        [78.73,20],
    ]]
    delta = 80
    cross_mid = [[
        [(12.5,1.27), (13.77,78.73+delta), 3],
        [(86.23,1.27),(87.5,78.73+delta), 3],
        [(0,78.73+delta), (13.135,80+delta), 2],
        [(13.135,77.46+delta),(86.865,80+delta),1],
        [(86.865,78.73+delta), (100,80+delta), 2],
        [(12.5, 0), (87.5,1.27), 1]
    ],[
        [78.73+delta,20],
    ]]
    diaphragms = 10
    simulation(L, cross_support, cross_mid, diaphragms)
