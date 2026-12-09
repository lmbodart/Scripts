#!/usr/bin/env python3
"""
Calidad de malla en el saco del aneurisma y aguas abajo, usando la centerline.

Como se detecta el saco: para cada punto de la pared se mide la distancia al punto
mas cercano de la centerline y se divide por el radio inscrito de ese punto
(MaximumInscribedSphereRadius). En un vaso normal el cociente es ~1; en un bulto
(saco) es > 1. Los puntos con cociente > --umbral-bulto se agrupan por conectividad
sobre la superficie y cada grupo es un candidato a saco.

Uso (pvpython o python con vtk):
  pvpython calidad_saco.py malla_final_sicn.vtu centerlines.vtk [opciones]

Entrada: el .vtu que escribe sicn_foam.py (tiene la celda-dato 'SICN').
Salidas:
  <salida>_region.vtu : malla con celda-dato 'region' (0 resto, 1 saco, 2 aguas abajo)
  <salida>_pared.vtp  : pared con 'exceso' (cociente) y 'bulto' (id de grupo, 0 = ninguno)
Abre ambos en ParaView para comprobar que la zona detectada es la correcta.
"""
import argparse
import sys
import numpy as np

N_RADIO = "MaximumInscribedSphereRadius"
TET, WEDGE = 10, 13
UMBRALES = (0.2, 0.3)


# ----------------------------------------------------------------------------
# Nucleo numerico (solo numpy)
# ----------------------------------------------------------------------------
def mas_cercano(A, B):
    """Distancia e indice del punto de B mas cercano a cada punto de A."""
    try:
        from scipy.spatial import cKDTree
        d, i = cKDTree(B).query(A)
        return d, i
    except ImportError:
        d = np.empty(len(A))
        idx = np.empty(len(A), int)
        paso = max(1, int(2e7 // (3 * len(B))))
        for s in range(0, len(A), paso):
            D = np.linalg.norm(A[s:s + paso, None, :] - B[None, :, :], axis=2)
            idx[s:s + paso] = D.argmin(axis=1)
            d[s:s + paso] = D.min(axis=1)
        return d, idx


def componentes(n, aristas, marcado):
    """Componentes conexas entre puntos marcados. Etiqueta -1 = no marcado."""
    padre = np.arange(n)

    def raiz(i):
        while padre[i] != i:
            padre[i] = padre[padre[i]]
            i = padre[i]
        return i

    E = aristas[marcado[aristas[:, 0]] & marcado[aristas[:, 1]]]
    for a, b in E:
        ra, rb = raiz(a), raiz(b)
        if ra != rb:
            padre[ra] = rb
    et = np.full(n, -1)
    for i in np.where(marcado)[0]:
        et[i] = raiz(i)
    return et


def buscar_bultos(pts_pared, aristas, pts_cl, rad_cl, umbral, min_puntos=50):
    """Devuelve (lista de bultos ordenada por tamano, exceso por punto, id de bulto por punto)."""
    d, idx = mas_cercano(pts_pared, pts_cl)
    exceso = d / rad_cl[idx]
    et = componentes(len(pts_pared), aristas, exceso > umbral)
    bultos = []
    for e in np.unique(et[et >= 0]):
        m = et == e
        if m.sum() < min_puntos:
            continue
        c = pts_pared[m].mean(axis=0)
        bultos.append(dict(
            mascara=m, n=int(m.sum()), centro=c,
            extension=float(np.linalg.norm(pts_pared[m] - c, axis=1).max()),
            ancla=int(np.bincount(idx[m]).argmax()),   # punto de la centerline del que "cuelga"
            exceso_max=float(exceso[m].max())))
    bultos.sort(key=lambda b: -b["n"])
    id_bulto = np.zeros(len(pts_pared), np.uint8)
    for k, b in enumerate(bultos, start=1):
        id_bulto[b["mascara"]] = min(k, 255)
    return bultos, exceso, id_bulto


def centroides(pts, con, ini, tipos):
    C = np.full((len(tipos), 3), np.nan)
    for t, nv in ((TET, 4), (WEDGE, 6)):
        idx = np.where(tipos == t)[0]
        if len(idx):
            C[idx] = pts[con[ini[idx][:, None] + np.arange(nv)]].mean(axis=1)
    return C


def tramo_aguas_abajo(lineas, pts_cl, rad_cl, ancla, k_radios):
    """Puntos de la centerline desde 'ancla' hacia los outlets, hasta k_radios radios
    de recorrido. Supone que cada linea esta ordenada de inlet a outlet."""
    p0, L = pts_cl[ancla], k_radios * rad_cl[ancla]
    sel = []
    for ln in lineas:
        d = np.linalg.norm(pts_cl[ln] - p0, axis=1)
        j = int(d.argmin())
        if d[j] > 0.5 * rad_cl[ancla]:
            continue                                   # esta linea no pasa por el ancla
        tramo = ln[j:]
        s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(pts_cl[tramo], axis=0), axis=1))])
        sel.append(tramo[s <= L])
    return np.unique(np.concatenate(sel)) if sel else np.array([ancla])


def mascara_tubo(C, pts_cl, rad_cl, ids, factor):
    """Celdas cuyo centroide esta a menos de factor*radio de los puntos 'ids' de la centerline."""
    m = np.zeros(len(C), bool)
    ok = ~np.isnan(C[:, 0])
    d, i = mas_cercano(C[ok], pts_cl[ids])
    m[ok] = d <= factor * rad_cl[ids][i]
    return m


def tamanos(pts, con, ini, tipos):
    """Arista media de cada tetraedro y altura media de cada prisma (NaN en otras celdas)."""
    ar = np.full(len(tipos), np.nan)
    al = np.full(len(tipos), np.nan)
    idx = np.where(tipos == TET)[0]
    if len(idx):
        P = pts[con[ini[idx][:, None] + np.arange(4)]]
        pares = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
        ar[idx] = np.mean([np.linalg.norm(P[:, a] - P[:, b], axis=1) for a, b in pares], axis=0)
    idx = np.where(tipos == WEDGE)[0]
    if len(idx):
        P = pts[con[ini[idx][:, None] + np.arange(6)]]
        al[idx] = np.linalg.norm(P[:, 3:] - P[:, :3], axis=2).mean(axis=1)
    return ar, al


def resumen(nombre, m, tipos, sicn, ar, al):
    """Imprime estadisticas de la region y devuelve la fraccion de tets con SICN < 0.3."""
    print(f"\n{nombre}: {int(m.sum())} celdas")
    frac = np.nan
    for t, nom in ((TET, "tets"), (WEDGE, "prismas")):
        k = m & (tipos == t)
        if not k.any():
            continue
        s = sicn[k]
        cuentas = "  ".join(f"<{u}: {int((s < u).sum())} ({100 * (s < u).mean():.2f} %)" for u in UMBRALES)
        print(f"  {nom:8s} n={int(k.sum()):8d}  SICN min {s.min():.3f}  p1 {np.percentile(s, 1):.3f}"
              f"  media {s.mean():.3f}   {cuentas}   <=0: {int((s <= 0).sum())}")
        if t == TET:
            print(f"           arista media de los tets: {np.nanmean(ar[k]):.4f}")
            frac = float((s < UMBRALES[1]).mean())
        else:
            print(f"           altura de prisma: min {np.nanmin(al[k]):.4f}  mediana {np.nanmedian(al[k]):.4f}")
    return frac


# ----------------------------------------------------------------------------
# Entrada / salida con VTK
# ----------------------------------------------------------------------------
def leer_vtu(ruta):
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(ruta)
    r.Update()
    ug = r.GetOutput()
    arr = ug.GetCellData().GetArray("SICN")
    if arr is None:
        raise RuntimeError("el .vtu no tiene la celda-dato 'SICN' (usa el que escribe sicn_foam.py)")
    c = ug.GetCells()
    off = vtk_to_numpy(c.GetOffsetsArray())
    return (ug, vtk_to_numpy(ug.GetPoints().GetData()).astype(float),
            vtk_to_numpy(c.GetConnectivityArray()), off[:-1],
            vtk_to_numpy(ug.GetCellTypesArray()), vtk_to_numpy(arr).astype(float))


def leer_centerline(ruta):
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    r = vtk.vtkPolyDataReader()
    r.SetFileName(ruta)
    r.Update()
    pd = r.GetOutput()
    pts = vtk_to_numpy(pd.GetPoints().GetData()).astype(float)
    arr = pd.GetFieldData().GetArray(N_RADIO) or pd.GetPointData().GetArray(N_RADIO)
    if arr is None:
        raise RuntimeError(f"la centerline no contiene el array '{N_RADIO}'")
    rad = vtk_to_numpy(arr).astype(float).ravel()
    if len(rad) != len(pts):
        raise RuntimeError("el array de radios no tiene un valor por punto de la centerline")
    lineas, c, ids = [], pd.GetLines(), vtk.vtkIdList()
    c.InitTraversal()
    while c.GetNextCell(ids):
        lineas.append(np.array([ids.GetId(k) for k in range(ids.GetNumberOfIds())]))
    return pts, rad, lineas


def superficie(ug):
    """Pared de la malla: puntos, aristas entre puntos y el polydata (para guardarlo)."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    f = vtk.vtkDataSetSurfaceFilter()
    f.SetInputData(ug)
    f.Update()
    pd = vtk.vtkPolyData()
    pd.DeepCopy(f.GetOutput())
    pts = vtk_to_numpy(pd.GetPoints().GetData()).astype(float)
    off = vtk_to_numpy(pd.GetPolys().GetOffsetsArray())
    con = vtk_to_numpy(pd.GetPolys().GetConnectivityArray())
    tam = np.diff(off)
    E = []
    for k in np.unique(tam):
        idx = np.where(tam == k)[0]
        V = con[off[idx][:, None] + np.arange(k)]
        for j in range(k):
            E.append(np.stack([V[:, j], V[:, (j + 1) % k]], axis=1))
    return pts, np.concatenate(E), pd


def guardar(obj, ruta, tipo):
    import vtk
    w = vtk.vtkXMLUnstructuredGridWriter() if tipo == "vtu" else vtk.vtkXMLPolyDataWriter()
    w.SetFileName(ruta)
    w.SetInputData(obj)
    w.Write()


def agregar(obj, datos, nombre, celda):
    from vtk.util.numpy_support import numpy_to_vtk
    a = numpy_to_vtk(datos, deep=True)
    a.SetName(nombre)
    (obj.GetCellData() if celda else obj.GetPointData()).AddArray(a)


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("vtu")
    ap.add_argument("centerline")
    ap.add_argument("--salida", default="saco")
    ap.add_argument("--umbral-bulto", type=float, default=1.5,
                    help="cociente distancia/radio por encima del cual la pared se considera bulto (1.5)")
    ap.add_argument("--saco", type=int, default=1, help="cual de los bultos detectados usar, 1 = el mayor")
    ap.add_argument("--centro", type=float, nargs=3, metavar=("X", "Y", "Z"),
                    help="centro del saco a mano (omite la deteccion)")
    ap.add_argument("--radio", type=float, help="radio de la zona del saco a mano (con --centro)")
    ap.add_argument("--margen", type=float, default=1.2, help="la esfera del saco = margen * extension (1.2)")
    ap.add_argument("--aguas-abajo", type=float, default=8.0,
                    help="longitud del tramo aguas abajo, en radios del vaso en el saco (8)")
    ap.add_argument("--ancho-tubo", type=float, default=1.5,
                    help="radio del tubo aguas abajo, en radios locales de la centerline (1.5)")
    a = ap.parse_args()

    ug, pts, con, ini, tipos, sicn = leer_vtu(a.vtu)
    pts_cl, rad_cl, lineas = leer_centerline(a.centerline)
    C = centroides(pts, con, ini, tipos)
    ar, al = tamanos(pts, con, ini, tipos)
    pared, aristas, pd = superficie(ug)

    bultos, exceso, id_bulto = buscar_bultos(pared, aristas, pts_cl, rad_cl, a.umbral_bulto)
    agregar(pd, exceso, "exceso", celda=False)
    agregar(pd, id_bulto, "bulto", celda=False)
    guardar(pd, f"{a.salida}_pared.vtp", "vtp")

    if a.centro:
        if not a.radio:
            sys.exit("Error: con --centro hay que dar tambien --radio")
        centro, radio = np.array(a.centro), a.radio
        ancla = int(mas_cercano(centro[None, :], pts_cl)[1][0])
        print(f"Saco indicado a mano: centro {np.round(centro, 3)}, radio {radio:.3f}")
    else:
        if not bultos:
            sys.exit(f"No se detecto ningun bulto con umbral {a.umbral_bulto}. Prueba con --umbral-bulto menor "
                     "o indica el saco con --centro X Y Z --radio R. Si la centerline entra en el saco, "
                     "esta deteccion no sirve y hay que usar --centro.")
        print(f"Bultos detectados (umbral {a.umbral_bulto}), de mayor a menor:")
        for k, b in enumerate(bultos[:6], start=1):
            print(f"  {k}: {b['n']} puntos de pared, centro {np.round(b['centro'], 3)}, "
                  f"extension {b['extension']:.3f}, exceso max {b['exceso_max']:.2f}")
        if not 1 <= a.saco <= len(bultos):
            sys.exit(f"Error: --saco debe estar entre 1 y {len(bultos)}")
        b = bultos[a.saco - 1]
        centro, radio, ancla = b["centro"], a.margen * b["extension"], b["ancla"]
        print(f"Usando el bulto {a.saco}. Comprueba en ParaView que es el saco (array 'bulto' en {a.salida}_pared.vtp).")

    region = np.zeros(len(tipos), np.uint8)
    ids_abajo = tramo_aguas_abajo(lineas, pts_cl, rad_cl, ancla, a.aguas_abajo)
    region[mascara_tubo(C, pts_cl, rad_cl, ids_abajo, a.ancho_tubo)] = 2
    with np.errstate(invalid="ignore"):
        region[np.linalg.norm(C - centro, axis=1) <= radio] = 1          # el saco manda sobre el tubo
    agregar(ug, region, "region", celda=True)
    guardar(ug, f"{a.salida}_region.vtu", "vtu")

    valida = ~np.isnan(sicn)
    f_glob = resumen("MALLA COMPLETA", valida, tipos, sicn, ar, al)
    f_saco = resumen("SACO", (region == 1) & valida, tipos, sicn, ar, al)
    f_abajo = resumen("AGUAS ABAJO", (region == 2) & valida, tipos, sicn, ar, al)

    print("\nComparacion (fraccion de tets con SICN < %.1f respecto a la malla completa):" % UMBRALES[1])
    for nom, f in (("saco", f_saco), ("aguas abajo", f_abajo)):
        if np.isnan(f) or np.isnan(f_glob) or f_glob == 0:
            print(f"  {nom}: sin datos suficientes")
            continue
        r = f / f_glob
        juicio = ("peor que el resto: conviene mirar el remallado local" if r > 2
                  else "algo peor que el resto" if r > 1.3 else "en linea con el resto")
        print(f"  {nom}: {r:.2f} veces la fraccion global -> {juicio}   (criterio orientativo)")
    print(f"\nEscrito: {a.salida}_region.vtu y {a.salida}_pared.vtp")


if __name__ == "__main__":
    main()
