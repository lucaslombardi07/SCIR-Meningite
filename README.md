<h1 align="center">SCIRD-Meningite — Simulação Espacial por Autômato Celular</h1>

<p align="center">
  <!-- Espaço para o GIF da simulação -->
  <img src="simulacao.gif" alt="Demonstração da simulação SCIRD" width="800"/>
</p>
<p><a href="ScientificReport_SCIR_Meningite.pdf">- Artigo</a></p>
<p><a href="sim_meningite_ac.py">- Script da simulação</a></p>

## Visão geral

Este repositório implementa um **autômato celular 2D** para estudar a dinâmica da **meningite meningocócica** com ênfase em **portadores assintomáticos (C)**, que sustentam a transmissão comunitária.  
O modelo é **SCIRD**: além de S/C/I/R, rastreamos **óbitos (D)** explicitamente (preto), com **riscos competitivos** (recuperação vs. óbito), sazonalidade anual e vizinhança de **Moore (8)**.

> **Por que importa?** Separar **C** de **I** permite testar intervenções que **reduzem colonização** (vacinas) ou **progressão clínica** (quimioprofilaxia), e ver **padrões espaciais** (aglomerados, frentes) que ODEs homogêneos não mostram.

---

## Recursos
- 🔶 **Modelo SCIRD** com sazonalidade: \(S \to C \to I \to (R,D)\).  
- 🧩 **Parâmetros centralizados** no topo do script (`PARAMS`) e CLI.  
- 🎞️ **GIF opcional** da simulação (full-canvas) com `--save_gif`.  
- 🟦 **Visualização ao vivo**: mapa (grid) + curvas S/C/I/R/D.


<h2 id="parâmetros">⚙️ Parâmetros (CLI/Defaults)</h2>
<table>
<thead>
<tr><th>Parâmetro</th><th>Default</th><th>Descrição</th></tr>
</thead>
<tbody>
<tr><td><code>H</code>, <code>W</code></td><td>100, 100</td><td>Dimensões do grid (células).</td></tr>
<tr><td><code>steps</code></td><td>365</td><td>Duração em dias.</td></tr>
<tr><td><code>neigh</code></td><td><code>moore</code></td><td>Vizinhança (<code>moore</code>=8; <code>vonneumann</code>=4).</td></tr>
<tr><td><code>seed</code></td><td>7</td><td>Semente PRNG.</td></tr>
<tr><td><code>lambda0</code></td><td>0.30</td><td>Força de infecção base.</td></tr>
<tr><td><code>rho</code></td><td>1e-4</td><td>Progressão <code>C→I</code> por passo.</td></tr>
<tr><td><code>gamma_c</code></td><td>0.011</td><td>Clearance de C (≈ 3 meses).</td></tr>
<tr><td><code>gamma_i</code></td><td>0.14</td><td>Recuperação clínica (≈ 7 dias).</td></tr>
<tr><td><code>mu_i</code></td><td>0.019</td><td>Óbito em I (CFR ≈ 12%).</td></tr>
<tr><td><code>eta</code></td><td>0.30</td><td>Peso relativo de I vs. C na infecção.</td></tr>
<tr><td><code>a</code>, <code>periodo</code>, <code>phi</code></td><td>0.10, 365.0, 0.0</td><td>Sazonalidade: amplitude, período e fase.</td></tr>
<tr><td><code>init_mode</code></td><td><code>single</code></td><td>Semente única ou <code>random</code>.</td></tr>
<tr><td><code>pC0</code>, <code>pI0</code></td><td>0.08, 0.001</td><td>Frações iniciais (se <code>init_mode=random</code>).</td></tr>
<tr><td><code>show_deaths</code></td><td>false</td><td>Mostra contador de óbitos no grid.</td></tr>
<tr><td><code>highlight_deaths</code></td><td>false</td><td>Destaque de D (preto) + curva D(t).</td></tr>
<tr><td><code>color_D</code></td><td>#000000</td><td>Cor do estado/curva D.</td></tr>
<tr><td><code>show_every</code></td><td>1</td><td>Atualização da tela a cada N passos.</td></tr>
<tr><td><code>save_gif</code>, <code>gif_filename</code>, <code>gif_fps</code></td><td>false, simulacao.gif, 8</td><td>Exportação da animação.</td></tr>
</tbody>
</table>
