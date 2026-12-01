package org.tesis.nesting;

import org.locationtech.jts.geom.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.time.LocalDateTime;
import java.util.*;
import java.util.stream.Collectors;

/**
 * Corre una configuración una sola vez y registra automáticamente métricas
 * de GRASP(1 semilla), GRASP multiarranque y del híbrido. No necesita
 * repetir el GRASP: las dos primeras son mediciones internas del mismo híbrido.
 *
 * Ejecución por defecto: smoke. Para las tres tablas: calibrate.
 * Para 30 corridas de comparación: compare. Para todo: all.
 */
public final class ExperimentRunner {
    private static final String VERSION = "tesis-corregida-2026-11-v1";
    private static final String HEADER = String.join(";", "IdCorrida", "Grupo", "Configuracion", "Metodo", "Repeticion",
            "Seed", "GRASP_SEEDS", "Alpha", "MemeticoLimite_s", "PiezasSolicitadas", "PiezasColocadas",
            "AreaPlancha", "AreaColocada", "AreaDesperdiciada", "AprovechamientoPct", "Ymax",
            "Tiempo_s", "Valido", "InvalidasDescartadas");

    private record Config(String group, String id, int graspSeeds, double alpha, int memSeconds, int repetitions) {}
    private record Data(String runId, String group, String config, String method, int rep, long seed,
                        int seeds, double alpha, int memSeconds, int demanded, int count,
                        double areaSheet, double areaPlaced, double wasted, double utilization,
                        double yMax, double timeSeconds, boolean valid, int rejected) {
        String csv() {
            return String.join(";", runId, group, config, method, Integer.toString(rep),
                Long.toString(seed), Integer.toString(seeds), fmt(alpha), Integer.toString(memSeconds),
                Integer.toString(demanded), Integer.toString(count), fmt(areaSheet), fmt(areaPlaced),
                fmt(wasted), fmt(utilization), fmt(yMax), fmt(timeSeconds), Boolean.toString(valid),
                Integer.toString(rejected));
        }
        static Data parse(String s) {
            String[] v = s.split(";", -1);
            if (v.length != 19) throw new IllegalArgumentException("CSV incompleto: " + s);
            return new Data(v[0],v[1],v[2],v[3],Integer.parseInt(v[4]),Long.parseLong(v[5]),
                    Integer.parseInt(v[6]),Double.parseDouble(v[7]),Integer.parseInt(v[8]),
                    Integer.parseInt(v[9]),Integer.parseInt(v[10]),Double.parseDouble(v[11]),
                    Double.parseDouble(v[12]),Double.parseDouble(v[13]),Double.parseDouble(v[14]),
                    Double.parseDouble(v[15]),Double.parseDouble(v[16]),Boolean.parseBoolean(v[17]),
                    Integer.parseInt(v[18]));
        }
    }
    private static String fmt(double x) { return String.format(Locale.ROOT, "%.8f", x); }
    private static String small(double x) { return String.format(Locale.ROOT, "%.2f", x); }

    public static void main(String[] args) throws Exception {
        String mode = args.length > 0 && !args[0].startsWith("--") ? args[0].toLowerCase(Locale.ROOT) : "smoke";
        Map<String,String> options = new LinkedHashMap<>();
        for (String arg : args) {
            if (!arg.startsWith("--") || !arg.contains("=")) continue;
            int eq = arg.indexOf('='); options.put(arg.substring(2, eq), arg.substring(eq+1));
        }
        if (!Set.of("smoke", "calibrate", "compare", "all", "report").contains(mode)) {
            System.out.println("Modos: smoke | calibrate | compare | all | report");
            System.out.println("Opciones: --dataset=input/dataset_L.csv --output=out/experimentos_v2 --seed=20261122 --reps=3 --compare-reps=30");
            return;
        }
        long baseSeed = Long.parseLong(options.getOrDefault("seed", "20261122"));
        Path input = Paths.get(options.getOrDefault("dataset", "input/dataset_L.csv"));
        Path output = Paths.get(options.getOrDefault("output", "out/experimentos_v2"));
        Files.createDirectories(output);
        if (!Files.isRegularFile(input)) throw new IllegalArgumentException("No existe el dataset: " + input);
        String dataHash = sha256(input);
        Path metadata = output.resolve("metadatos.txt");
        if (Files.exists(metadata)) {
            String content = Files.readString(metadata);
            if (!content.contains("VERSION="+VERSION+"\n") || !content.contains("DATASET_SHA256="+dataHash+"\n")
                    || !content.contains("BASE_SEED="+baseSeed+"\n")) {
                throw new IllegalStateException("Salida corresponde a otro dataset/versión. Cambia --output para no mezclar corridas.");
            }
        } else {
            Files.writeString(metadata, "VERSION="+VERSION+"\nDATASET="+input.toAbsolutePath()+
                    "\nDATASET_SHA256="+dataHash+"\nBASE_SEED="+baseSeed+"\nJAVA="+System.getProperty("java.version")+
                    "\nINICIO="+LocalDateTime.now()+"\nFORMATO=CSV separado por punto y coma, decimal punto"+
                    "\nMETRICA=Área geométrica disponible de la plancha excluyendo huecos; márgenes de clearance no se restan del denominador"+
                    "\nMARGEN=Cada pieza se expande individualmente en clearance; dos piezas requieren la suma de márgenes\n",
                    StandardCharsets.UTF_8);
        }

        GeometryFactory gf = new GeometryFactory(new PrecisionModel(PrecisionModel.FLOATING),0);
        List<VertexRow> vertexRows = CsvGeometryReader.readCsv(input.toString());
        Polygon sheet = GeomUtils.buildSheet(vertexRows, gf); // sin inset global duplicado
        List<PartSpec> specs = GeomUtils.buildParts(vertexRows, gf);
        if (specs.isEmpty()) throw new IllegalStateException("Sin tipos PART en el dataset");
        Map<String,PartSpec> partIndex = PlacementValidator.index(specs);
        System.out.println("Plancha utilizable=" + small(sheet.getArea()) + " | Tipos=" + specs.size() +
                " | Piezas=" + specs.stream().mapToInt(s -> Math.max(1,s.qty)).sum()+
                " | Zonas excluidas procesadas por diferencia geométrica");

        int calReps = Integer.parseInt(options.getOrDefault("reps", "3"));
        int compareReps = Integer.parseInt(options.getOrDefault("compare-reps", "30"));
        List<Config> plans = new ArrayList<>();
        if (mode.equals("smoke")) {
            plans.add(new Config("SMOKE", "prueba_inicial", 1, -1.0, 3, 1));
        }
        if (mode.equals("calibrate") || mode.equals("all")) {
            for (int seeds: new int[]{3,5,8,10}) plans.add(new Config("CAL_SEEDS", "seeds_"+seeds,seeds,0.4,120,calReps));
            for (double alpha : new double[]{-1.0,0.2,0.4,0.6,0.8}) plans.add(new Config("CAL_ALPHA", "alpha_"+alpha,8,alpha,120,calReps));
            for (int secs: new int[]{60,120,180}) plans.add(new Config("CAL_TIME", "tiempo_"+secs,8,-1.0,secs,calReps));
        }
        if (mode.equals("compare") || mode.equals("all")) {
            plans.add(new Config("COMPARACION", "final_8_-1_120",8,-1.0,120,compareReps));
        }
        Path csv = output.resolve("corridas.csv");
        Map<String,List<Data>> previous = loadRows(csv);
        for (Config cfg : plans) {
            for (int rep=1; rep<=cfg.repetitions; rep++) {
                String runId = cfg.group + "_" + cfg.id + "_" + String.format(Locale.ROOT,"%03d",rep);
                if (previous.containsKey(runId)) {
                    int found = previous.get(runId).size();
                    if (found == 4) {
                        System.out.println("OMITIDA corrida existente: " + runId);
                        continue;
                    }
                    throw new IllegalStateException("Corrida incompleta en " + csv + ": " + runId +
                            " ("+found+" filas). Muévela a otra carpeta y vuelve a ejecutar para evitar mezclas.");
                }
                long seed = baseSeed + (rep-1) * 100003L;
                System.out.println("\nEJECUTANDO " + runId + " | seed=" + seed);
                Path log = output.resolve("logs").resolve(runId+".log");
                Files.createDirectories(log.getParent());
                HybridResult result = HybridGraspMemeticPlacer.placeWithStats(sheet, specs, cfg.graspSeeds,
                        cfg.memSeconds * 1000L, cfg.alpha, log.toString(), seed);
                List<Data> emitted = new ArrayList<>(4);
                int countDemanded = specs.stream().mapToInt(s -> Math.max(1,s.qty)).sum();
                emitted.add(row(runId,cfg,"GRASP_1",rep,seed,countDemanded,
                        result.singleGraspCount,sheet.getArea(),result.singleGraspArea,result.singleGraspYMax,
                        result.singleGraspMs/1000.0,true,0));
                emitted.add(row(runId,cfg,"GRASP_MULTI",rep,seed,countDemanded,
                        result.bestGraspCount,sheet.getArea(),result.bestGraspArea,result.bestGraspYMax,
                        result.graspStageMs/1000.0,true,0));
                emitted.add(row(runId,cfg,"MEMETICO_INTERNO",rep,seed,countDemanded,
                        result.memeticCount,sheet.getArea(),result.memeticArea,result.memeticYMax,
                        result.memeticStageMs/1000.0,true,0));
                PlacementValidator.Result check = PlacementValidator.validate(sheet, specs, result.solution);
                emitted.add(row(runId,cfg,"HIBRIDO",rep,seed,countDemanded,
                        result.placedCount,sheet.getArea(),result.areaPlaced,result.yMax,
                        result.elapsedMs/1000.0,check.valid(),result.invalidRemoved + check.invalidPieces()));
                if (!check.valid()) {
                    throw new IllegalStateException("Solución inválida, se descarta y se detiene: " + runId);
                }
                writeRows(csv, emitted);
                if (cfg.group.equals("COMPARACION") || cfg.group.equals("SMOKE")) {
                    Path svg = output.resolve("svg").resolve(runId + ".svg");
                    Files.createDirectories(svg.getParent());
                    Files.writeString(svg, SvgWriter.toSVG(sheet, result.solution), StandardCharsets.UTF_8);
                }
                previous.put(runId, emitted);
                System.out.println("FINAL " + runId + " | " + small(result.utilizationPct) +
                        "% | Grasp1="+small(result.singleGraspUtilizationPct)+
                        "% | GraspMulti="+small(result.bestGraspUtilizationPct)+"%");
                generateReports(output, previous.values().stream().flatMap(List::stream).toList());
            }
        }
        generateReports(output, previous.values().stream().flatMap(List::stream).toList());
        System.out.println("\nFINALIZADO. CSV, tablas y resúmenes en: " + output.toAbsolutePath());
        if (mode.equals("smoke")) System.out.println("Prueba corta realizada. Para resultados de tesis usa calibrate / compare / all.");
    }

    private static Data row(String id, Config c, String method, int rep, long seed,
                            int demanded, int count, double sheet, double area, double ymax,
                            double elapsed, boolean valid, int rejected) {
        return new Data(id,c.group,c.id,method,rep,seed,c.graspSeeds,c.alpha,c.memSeconds,
                demanded,count,sheet,area,Math.max(0,sheet-area),sheet>0?area*100.0/sheet:0,
                ymax,elapsed,valid,rejected);
    }

    private static void writeRows(Path out, List<Data> emitted) throws IOException {
        boolean newFile = !Files.exists(out);
        try (BufferedWriter writer = Files.newBufferedWriter(out, StandardCharsets.UTF_8,
                StandardOpenOption.CREATE, StandardOpenOption.APPEND)) {
            if (newFile) { writer.write(HEADER); writer.newLine(); }
            for (Data d: emitted) { writer.write(d.csv()); writer.newLine(); }
        }
    }

    private static Map<String,List<Data>> loadRows(Path csv) throws IOException {
        Map<String,List<Data>> found = new LinkedHashMap<>();
        if (!Files.exists(csv)) return found;
        try (BufferedReader br = Files.newBufferedReader(csv,StandardCharsets.UTF_8)) {
            String line = br.readLine();
            if (!HEADER.equals(line)) throw new IllegalStateException("Encabezado de corrida incompatible: " + csv);
            while((line = br.readLine()) != null) {
                if (line.isBlank()) continue;
                Data d = Data.parse(line);
                found.computeIfAbsent(d.runId,k->new ArrayList<>()).add(d);
            }
        }
        return found;
    }

    private static String sha256(Path path) throws Exception {
        MessageDigest d=MessageDigest.getInstance("SHA-256");
        byte[] hash=d.digest(Files.readAllBytes(path));
        StringBuilder hex = new StringBuilder();
        for(byte b:hash) hex.append(String.format(Locale.ROOT,"%02x",b & 0xff));
        return hex.toString();
    }

    private static void generateReports(Path out, List<Data> all) throws IOException {
        List<Data> valid = all.stream().filter(d->d.valid).toList();
        Map<String,List<Data>> groups = valid.stream().collect(Collectors.groupingBy(
                d -> d.group+"|"+d.config+"|"+d.method,LinkedHashMap::new,Collectors.toList()));
        StringBuilder summary = new StringBuilder("Grupo;Configuracion;Metodo;N;MediaAprovechamientoPct;DesvAprovechamientoPct;MediaYmax;MediaTiempo_s;MediaPiezas;MediaArea;MediaDesperdicio\n");
        for(List<Data> data : groups.values()) {
            Data first=data.get(0);
            summary.append(first.group).append(';').append(first.config).append(';').append(first.method)
                    .append(';').append(data.size()).append(';')
                    .append(fmt(avg(data,0))).append(';').append(fmt(sd(data))).append(';')
                    .append(fmt(avg(data,1))).append(';').append(fmt(avg(data,2))).append(';')
                    .append(fmt(avg(data,3))).append(';').append(fmt(avg(data,4))).append(';')
                    .append(fmt(avg(data,5))).append('\n');
        }
        Files.writeString(out.resolve("resumen.csv"), summary, StandardCharsets.UTF_8);
        markdownTable(out,"tabla_1_grasp_seeds.md","CAL_SEEDS",valid);
        markdownTable(out,"tabla_2_alpha.md","CAL_ALPHA",valid);
        markdownTable(out,"tabla_3_tiempo_memetico.md","CAL_TIME",valid);
        markdownTable(out,"tabla_comparacion.md","COMPARACION",valid);
    }
    private static double avg(List<Data> d,int field) {
        return d.stream().mapToDouble(x->switch(field){
            case 0 -> x.utilization; case 1 -> x.yMax; case 2 -> x.timeSeconds;
            case 3 -> x.count; case 4 -> x.areaPlaced; case 5 -> x.wasted; default -> 0;
        }).average().orElse(0);
    }
    private static double sd(List<Data> d) {
        if(d.size()<=1)return 0;
        double mean=avg(d,0),sum=0;
        for(Data x:d)sum+=(x.utilization-mean)*(x.utilization-mean);
        return Math.sqrt(sum/(d.size()-1));
    }
    private static void markdownTable(Path out, String filename, String group, List<Data> valid) throws IOException {
        Map<String,List<Data>> by = valid.stream().filter(d->d.group.equals(group) && d.method.equals("HIBRIDO"))
                .collect(Collectors.groupingBy(d->d.config,LinkedHashMap::new,Collectors.toList()));
        StringBuilder sb = new StringBuilder();
        if(group.equals("COMPARACION")) {
            Map<String,List<Data>> byAlgo = valid.stream().filter(d->d.group.equals("COMPARACION"))
                    .collect(Collectors.groupingBy(d->d.method,LinkedHashMap::new,Collectors.toList()));
            sb.append("# Comparación de métodos sobre las mismas semillas\n\n| Método | Corridas | Aprovechamiento medio (%) | Desv. estándar | Ymax medio | Tiempo medio (s) |\n|---|---:|---:|---:|---:|---:|\n");
            for (var e:byAlgo.entrySet()) {
                List<Data> v=e.getValue();
                sb.append("| ").append(e.getKey()).append(" | ").append(v.size()).append(" | ").append(small(avg(v,0)))
                    .append(" | ").append(small(sd(v))).append(" | ").append(small(avg(v,1)))
                    .append(" | ").append(small(avg(v,2))).append(" |\n");
            }
        } else {
            sb.append("# ").append(group).append("\n\n");
            sb.append(switch(group) {
                case "CAL_SEEDS" -> "| GRASP_SEEDS | α fijo | Aprovechamiento medio (%) | Ymax medio | Tiempo real medio (s) | N |\n";
                case "CAL_ALPHA" -> "| GRASP_SEEDS fijo | α | Aprovechamiento medio (%) | Ymax medio | Tiempo real medio (s) | N |\n";
                default -> "| Tiempo límite memético (s) | Aprovechamiento medio (%) | Ymax medio | Tiempo total medio (s) | N |\n";
            });
            sb.append(group.equals("CAL_TIME") ? "|---|---:|---:|---:|---:|\n" : "|---|---:|---:|---:|---:|---:|\n");
            for(var e:by.entrySet()) {
                List<Data> v=e.getValue();Data d=v.get(0);
                String prefix=switch(group){
                    case "CAL_SEEDS" -> d.seeds+" | "+small(d.alpha);
                    case "CAL_ALPHA" -> d.seeds+" | "+small(d.alpha);
                    default -> Integer.toString(d.memSeconds);
                };
                sb.append("| ").append(prefix).append(" | ").append(small(avg(v,0))).append(" | ").append(small(avg(v,1)))
                    .append(" | ").append(small(avg(v,2))).append(" | ").append(v.size()).append(" |\n");
            }
        }
        sb.append("\n*Resultados de la versión corregida; no son los valores históricos de la tesis.*\n");
        Files.writeString(out.resolve(filename),sb,StandardCharsets.UTF_8);
    }
}
