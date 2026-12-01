"""Analiza las corridas generadas por ExperimentRunner, sin reingresar números.
Uso: python analizar_resultados.py out/experimentos_v2
Requiere: pip install numpy pandas scipy matplotlib
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main(out_dir: Path):
    path = out_dir / 'corridas.csv'
    if not path.is_file():
        raise SystemExit(f'No se encontró {path}. Ejecuta primero: java -jar ... compare')
    df = pd.read_csv(path, sep=';', encoding='utf-8')
    compare = df.loc[(df.Grupo == 'COMPARACION') & (df.Valido == True)]
    if compare.empty:
        print('No hay corridas de comparación todavía; las tablas de calibración siguen disponibles.')
        return
    pivot = compare.pivot_table(index='IdCorrida', columns='Metodo', values='AprovechamientoPct', aggfunc='first')
    required = ['GRASP_1', 'GRASP_MULTI', 'HIBRIDO']
    paired = pivot.dropna(subset=required).copy()
    n = len(paired)
    if n < 3:
        print(f'Solo {n} conjuntos completos; faltan observaciones para pruebas estadísticas (al menos 3).')
        return
    lines = ['RESULTADOS ESTADÍSTICOS — versión de algoritmos corregidos',
             'IMPORTANTE: las tres configuraciones comparten semillas y ejecución. Diseño emparejado.',
             f'Corridas emparejadas: {n}', '']
    shapiro = {}
    for method in required:
        vals=paired[method].to_numpy(dtype=float)
        shapiro[method] = stats.shapiro(vals) if n <= 5000 else None
        lines.append(f'{method}: media={vals.mean():.6f}% sd={vals.std(ddof=1):.6f} p_Shapiro={shapiro[method].pvalue:.8g}'
                     if shapiro[method] else f'{method}: media={vals.mean():.6f}%')
    lines.append('')
    summaries=[]
    for baseline in ['GRASP_1', 'GRASP_MULTI']:
        d=paired['HIBRIDO'].to_numpy()-paired[baseline].to_numpy()
        paired_t=stats.ttest_rel(paired['HIBRIDO'],paired[baseline]); normal_diff=stats.shapiro(d)
        wilcoxon = stats.wilcoxon(d) if not np.allclose(d, 0) else None
        # Welch se registra solo como sensibilidad con muestras no independientes.
        welch=stats.ttest_ind(paired['HIBRIDO'],paired[baseline],equal_var=False)
        levene=stats.levene(paired['HIBRIDO'],paired[baseline])
        ci=stats.t.interval(0.95,df=n-1,loc=d.mean(),scale=stats.sem(d)) if np.std(d,ddof=1)>0 else (d.mean(),d.mean())
        lines.extend([f'HIBRIDO vs {baseline}',
                      f'Diferencia media (pp) = {np.mean(d):.6f}',
                      f'IC 95% diferencia (pp) = [{ci[0]:.6f}, {ci[1]:.6f}]',
                      f'Shapiro de diferencias p = {normal_diff.pvalue:.8g}',
                      f'T emparejada p = {paired_t.pvalue:.8g}',
                      f'Wilcoxon (alternativa no paramétrica) p = {wilcoxon.pvalue:.8g}' if wilcoxon else 'Wilcoxon: diferencias nulas',
                      f'Levene p = {levene.pvalue:.8g} (referencial)',
                      f'T de Welch p = {welch.pvalue:.8g} (sensibilidad, NO prueba principal por apareamiento)', ''])
        summaries.append({'Comparacion':f'HIBRIDO vs {baseline}','N':n,
                          'DifMediaPuntos':float(d.mean()),'CI95Inferior':float(ci[0]),
                          'CI95Superior':float(ci[1]),'ShapiroDiferenciasP':normal_diff.pvalue,
                          'TPareadaP':paired_t.pvalue,'WilcoxonP':wilcoxon.pvalue if wilcoxon else None,'LeveneP':levene.pvalue,'WelchP':welch.pvalue})
    (out_dir/'estadisticas.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    pd.DataFrame(summaries).to_csv(out_dir/'estadisticas.csv',sep=';',index=False)

    fig,ax=plt.subplots(figsize=(9,5));ax.boxplot([paired[m] for m in required],tick_labels=required)
    ax.set_ylabel('Aprovechamiento (%)');ax.set_title('Comparación de aprovechamiento (corridas emparejadas)')
    ax.grid(axis='y',alpha=.3);fig.tight_layout();fig.savefig(out_dir/'boxplot.png',dpi=160);plt.close(fig)

    fig,ax=plt.subplots(figsize=(9,5)); ax.plot(np.arange(1,n+1),paired['HIBRIDO']-paired['GRASP_1'],'o-',label='Híbrido - GRASP_1')
    ax.plot(np.arange(1,n+1),paired['HIBRIDO']-paired['GRASP_MULTI'],'s-',label='Híbrido - GRASP_MULTI')
    ax.axhline(0,color='black',lw=1);ax.set_xlabel('Corrida emparejada');ax.set_ylabel('Diferencia (puntos porcentuales)')
    ax.legend();ax.grid(alpha=.3);fig.tight_layout();fig.savefig(out_dir/'diferencias_por_corrida.png',dpi=160);plt.close(fig)

    fig,ax=plt.subplots(figsize=(9,5)); means=[paired[m].mean() for m in required]
    ax.bar(required,means);ax.set_ylabel('Media de aprovechamiento (%)');ax.set_ylim(0,max(means)*1.15)
    for i,v in enumerate(means): ax.text(i,v,f'{v:.2f}%',ha='center',va='bottom')
    fig.tight_layout();fig.savefig(out_dir/'medias.png',dpi=160);plt.close(fig)
    print(f'Informe estadístico y 3 gráficos generados en {out_dir}.')


if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path('out/experimentos_v2'))
