import os
import pandas as pd

#target = [0, 2, 4, 6, 8, 14, 21, 28, 35, 42, 49, 56, 63, 70, 77, 84, 91, 98, 105, 112, 119, 126, 133, 140]
target = [10, 14, 21, 42, 105, 112, 140]
files = [
    "nAb_pcv2a.csv", "nAb_r_pcv2a.csv", "nAb_r_pcv2ab.csv"
]

for f in files:
    if not os.path.exists(f):
        print(f"[! ] Arquivo não encontrado: {f}")
        continue
    df = pd.read_csv(f, header=None)

    n = len(target)
    # Ajusta número de linhas
    if len(df) < n:
        for _ in range(n - len(df)):
            df.loc[len(df)] = [None] * df.shape[1]
    elif len(df) > n:
        df = df.iloc[:n, :]

    # Substitui 1ª coluna
    df.iloc[:, 0] = target
    
    df.iloc[:, 1] = (10**pd.to_numeric(df.iloc[:, 1], errors="coerce")).round(3)

    #df.iloc[:,1] = df.iloc[:,1].round(3)

    out = f.replace(".csv", "_exponencial.csv")
    df.to_csv(out, index=False, header=False)
    print(f"[ok] Salvo: {out}")

