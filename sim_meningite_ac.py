import argparse
import math
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import colors

# imageio é opcional: só exigido ao salvar GIF
try:
    import imageio.v2 as imageio  
except Exception:
    imageio = None

# ===============================
# CONFIGURAÇÃO PADRÃO DO MODELO
# ===============================
PARAMS = {
    "H":        (100,  "Altura do grid"),
    "W":        (100,  "Largura do grid"),
    "steps":    (365,  "Passos de simulação"),
    "neigh":    ("moore", "Tipo de vizinhança ('moore'=8, 'vonneumann'=4)"),
    "seed":     (7,    "Semente PRNG"),

    # Epidemiologia
    "lambda0":  (0.40, "Força de infecção base (probabilidade por vizinho por passo)"),
    "rho":      (0.008,"Probabilidade C->I (progressão para doença invasiva) por passo"),
    "gamma_c":  (0.01, "Probabilidade C->R (clearance da colonização) por passo"),
    "gamma_i":  (0.08, "Probabilidade I->R (recuperação) por passo"),
    "mu_i":     (0.012,"Prob. I->D (óbito) por passo; CFR ≈ mu_i/(mu_i+gamma_i)"),
    "eta":      (0.3,  "Peso relativo de vizinhos I em relação a C na infecção (0..1)"),

    # Sazonalidade
    "a":        (0.10, "Amplitude sazonal (0 = sem sazonalidade)"),
    "periodo":  (365.0,"Período da sazonalidade (em dias)"),
    "phi":      (0.0,  "Fase da sazonalidade (em radianos)"),

    # Inicialização
    "init_mode":("random","'single'=um infectado central; 'random'=aleatório"),
    "pC0":      (0.01, "Fração inicial de C (se init_mode='random')"),
    "pI0":      (0.002,"Fração inicial de I (se init_mode='random')"),

    # Visualização / saída
    "show_deaths":     (False, "Mostra óbitos cumulativos sobre o grid (texto)"),
    "highlight_deaths":(False, "Destacar óbitos como estado próprio (preto) no grid e curva D no gráfico"),
    "color_D":         ("#000000", "Cor para óbitos (grid e curva) quando highlight_deaths=1"),
    "show_every":      (1,     "Atualiza a tela a cada N passos"),
    "save_gif":        (False, "Exportar animação como GIF"),
    "gif_filename":    ("simulacao.gif", "Nome/caminho do GIF exportado"),
    "gif_fps":         (8,     "Frames por segundo do GIF exportado"),
}

# ----------------------------
# Vizinhança
# ----------------------------
NEIGHBOR_OFFSETS = {
    "moore": [(-1,-1),(-1,0),(-1,1),(0,-1),(0,1),(1,-1),(1,0),(1,1)],
    "vonneumann": [(-1,0),(1,0),(0,-1),(0,1)]
}

# ----------------------------
# Utilitários
# ----------------------------
def seasonal_lambda(t, lambda0, a, periodo, phi):
    lam = lambda0 * (1.0 + a * math.cos(2.0*math.pi * (t/periodo) + phi))
    return max(0.0, lam)

def make_cmap(highlight_deaths: bool, color_D: str):
    """Cria o colormap categórico (S,C,I,R[,D]) e o normalizador."""
    # Cores fixas para S,C,I,R (consistentes com as curvas)
    color_S = '#1f77b4'  # azul
    color_C = '#d62728'  # vermelho
    color_I = '#ff7f0e'  # laranja
    color_R = '#2ca02c'  # verde

    if highlight_deaths:
        cmap_list = [color_S, color_C, color_I, color_R, color_D]
        bounds = [-0.5, 0.5, 1.5, 2.5, 3.5, 4.5]
    else:
        cmap_list = [color_S, color_C, color_I, color_R]
        bounds = [-0.5, 0.5, 1.5, 2.5, 3.5]

    cmap_custom = colors.ListedColormap(cmap_list)
    norm = colors.BoundaryNorm(bounds, cmap_custom.N)
    return cmap_custom, norm, (color_S, color_C, color_I, color_R)

# ----------------------------
# Núcleo do AC SCIR (com óbitos)
# ----------------------------
def step_scir(grid, rng, neigh='moore', lambda_t=0.3, rho=0.01,
              gamma_c=0.03, gamma_i=0.1, mu_i=0.0, eta=0.5,
              highlight_deaths=False):
    """
    Atualização síncrona do AC:
      0=S, 1=C, 2=I, 3=R; se highlight_deaths=True, 4=D (óbito) é estado próprio.
    """
    H, W = grid.shape
    offsets = NEIGHBOR_OFFSETS[neigh]
    nref = 8 if neigh == 'moore' else 4

    # Conta vizinhos C e I (sem SciPy)
    nC = np.zeros_like(grid, dtype=np.int16)
    nI = np.zeros_like(grid, dtype=np.int16)
    for dy, dx in offsets:
        nC += np.roll(np.roll((grid == 1).astype(np.int16), dy, axis=0), dx, axis=1)
        nI += np.roll(np.roll((grid == 2).astype(np.int16), dy, axis=0), dx, axis=1)

    # Probabilidade de infecção de S
    wC, wI = 1.0, eta
    hazard = lambda_t * (wC*nC + wI*nI) / float(nref)
    p_inf = 1.0 - np.exp(-hazard)

    # Aleatoriedade
    U = rng.random(grid.shape)
    V = rng.random(grid.shape)
    Wrec = rng.random(grid.shape)

    new_grid = grid.copy()

    # S -> C
    mask_S_to_C = (grid == 0) & (U < p_inf)
    new_grid[mask_S_to_C] = 1

    # C -> I e C -> R (exclusivos)
    mask_C = (grid == 1)
    mask_C_to_I = mask_C & (V < rho)
    mask_C_remaining = mask_C & (~mask_C_to_I)
    mask_C_to_R = mask_C_remaining & (Wrec < gamma_c)
    new_grid[mask_C_to_I] = 2
    new_grid[mask_C_to_R] = 3

    # I -> (R ou D) por riscos competitivos (γi e μi)
    I_mask = (grid == 2)
    new_deaths = 0
    if gamma_i > 0 or mu_i > 0:
        p_event = 1.0 - np.exp(-(gamma_i + mu_i))  # algum evento neste passo
        Zevent = rng.random(grid.shape)
        happen = I_mask & (Zevent < p_event)

        death_prob = (mu_i / (gamma_i + mu_i)) if (gamma_i + mu_i) > 0 else 0.0
        Zwhich = rng.random(grid.shape)
        toD = happen & (Zwhich < death_prob)  # óbito
        toR = happen & (~toD)                 # recuperação

        if highlight_deaths:
            new_grid[toD] = 4  # estado 4 = D (preto)
        else:
            new_grid[toD] = 3  # visual como R (se não destacar)

        new_grid[toR] = 3
        new_deaths = int(toD.sum())

    return new_grid, new_deaths

# ----------------------------
# Simulação + Visualização
# ----------------------------
def run_sim(H=100, W=100, steps=300, neigh='moore', seed=7,
            lambda0=0.40, rho=0.01, gamma_c=0.03, gamma_i=0.08, mu_i=0.012,
            a=0.10, periodo=365.0, phi=0.0, eta=0.5,
            init_mode='single', pC0=0.0, pI0=0.01, show_every=1,
            save_gif=False, gif_filename="simulacao.gif", gif_fps=5,
            show_deaths=False, highlight_deaths=False, color_D="#000000"):

    rng = np.random.default_rng(seed)
    grid = np.zeros((H, W), dtype=np.int8)  # tudo suscetível

    # Inicialização
    if init_mode == 'random':
        U = rng.random((H, W))
        grid[U < pI0] = 2  # infectados raros
        if pC0 > 0.0:
            V = rng.random((H, W))
            grid[(grid == 0) & (V < pC0)] = 1  # carreadores
    else:
        grid[H//2, W//2] = 2  # um I central

    # Séries
    S_series, C_series, I_series, R_series, D_series = [], [], [], [], []
    cumulative_deaths = 0

    # Figura
    fig = plt.figure(figsize=(10, 4.5))
    ax_grid = fig.add_subplot(1, 2, 1)
    ax_curv = fig.add_subplot(1, 2, 2)

    death_txt = None
    if show_deaths:
        death_txt = ax_grid.text(0.02, 0.02, "", transform=ax_grid.transAxes,
                                 color='w', fontsize=10,
                                 bbox=dict(facecolor='k', alpha=0.35, pad=3))

    # Colormap depende de highlight_deaths
    cmap_custom, norm, (color_S, color_C, color_I, color_R) = make_cmap(highlight_deaths, color_D)

    im = ax_grid.imshow(grid, cmap=cmap_custom, norm=norm, interpolation='nearest')
    ax_grid.set_title("Autômato Celular SCIR\n0=S, 1=C, 2=I, 3=R" + ("; 4=D" if highlight_deaths else ""))
    ax_grid.set_xticks([]); ax_grid.set_yticks([])

    lineS, = ax_curv.plot([], [], label='S', color=color_S)
    lineC, = ax_curv.plot([], [], label='C', color=color_C)
    lineI, = ax_curv.plot([], [], label='I', color=color_I)
    lineR, = ax_curv.plot([], [], label='R', color=color_R)
    lineD = None
    if highlight_deaths:
        lineD, = ax_curv.plot([], [], label='D', color=color_D, linewidth=2)

    ax_curv.set_xlim(0, steps)
    ax_curv.set_ylim(0, 1)
    ax_curv.set_xlabel("Tempo (dias)")
    ax_curv.set_ylabel("Fração")
    ax_curv.legend(loc='best')
    fig.tight_layout()

    frames = []

    for t in range(steps + 1):
        # séries (frações) — usa minlength=5 para acomodar D=4 quando ativo
        counts = np.bincount(grid.ravel(), minlength=5).astype(float) / (H*W)
        S_series.append(counts[0]); C_series.append(counts[1])
        I_series.append(counts[2]); R_series.append(counts[3])
        D_series.append(counts[4])

        if t % show_every == 0:
            im.set_data(grid)
            ax_grid.set_title(f"Autômato Celular SCIR (t={t})" + (" — com D" if highlight_deaths else ""))
            x = np.arange(len(S_series))
            lineS.set_data(x, S_series)
            lineC.set_data(x, C_series)
            lineI.set_data(x, I_series)
            lineR.set_data(x, R_series)
            if highlight_deaths and lineD is not None:
                lineD.set_data(x, D_series)
            ax_curv.set_xlim(0, max(steps, len(S_series)))

            if show_deaths and death_txt is not None:
                death_txt.set_text(f"Óbitos cumulativos: {cumulative_deaths}")

            plt.pause(0.001)

            if save_gif:
                if imageio is None:
                    raise RuntimeError("Para salvar GIF, instale: pip install imageio")
                fig.canvas.draw()
                rgba = np.asarray(fig.canvas.buffer_rgba())
                frame = rgba[..., :3].copy()
                frames.append(frame)

        if t == steps:
            break

        lam_t = seasonal_lambda(t, lambda0=lambda0, a=a, periodo=periodo, phi=phi)
        grid, d_new = step_scir(grid, rng, neigh=neigh, lambda_t=lam_t, rho=rho,
                                gamma_c=gamma_c, gamma_i=gamma_i, mu_i=mu_i, eta=eta,
                                highlight_deaths=highlight_deaths)
        cumulative_deaths += d_new

    if save_gif and frames:
        imageio.mimsave(gif_filename, frames, fps=gif_fps)
        print(f"GIF salvo como {gif_filename}")

    print(f"Óbitos cumulativos (I→D): {cumulative_deaths}")
    plt.show()

# ----------------------------
# CLI a partir de PARAMS
# ----------------------------
def parse_args():
    p = argparse.ArgumentParser(description="Simulação espacial SCIR (Autômato Celular) com visualização ao vivo.")
    for key, (default, helptext) in PARAMS.items():
        argname = f"--{key}"
        if isinstance(default, bool):
            p.add_argument(argname, action="store_true", help=helptext)
        else:
            p.add_argument(argname, type=type(default), default=default, help=helptext)
    return p.parse_args()

if __name__ == "__main__":
    args = vars(parse_args())
    run_sim(**args)