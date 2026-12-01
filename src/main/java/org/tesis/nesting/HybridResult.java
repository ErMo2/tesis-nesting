package org.tesis.nesting;

import java.util.List;

/**
 * Clase para almacenar el resultado final del algoritmo híbrido,
 * incluyendo la solución y las estadísticas.
 */
public class HybridResult {
    public List<PlacedPart> solution;
    public int corrida;
    public long seed;
    public int toPlace;
    public int placedCount;
    public double areaPlaced;
    public double areaSheet;
    public double areaWaste;
    public double yMax;
    public double utilizationPct;
    public long elapsedMs;
    public String algo;
    public long baseSeed;
    public double singleGraspArea, singleGraspUtilizationPct, singleGraspYMax;
    public int singleGraspCount;
    public long singleGraspMs;
    public double bestGraspArea, bestGraspUtilizationPct, bestGraspYMax;
    public int bestGraspCount;
    public double memeticArea, memeticUtilizationPct, memeticYMax;
    public int memeticCount;
    public long graspStageMs, memeticStageMs;
    public int invalidRemoved; // piezas descartadas al validar resultados intermedios
}



