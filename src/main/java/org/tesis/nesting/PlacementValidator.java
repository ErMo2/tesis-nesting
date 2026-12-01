package org.tesis.nesting;

import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.Polygon;
import java.util.*;

/** Valida exactamente las restricciones del experimento, no modifica geometrías. */
public final class PlacementValidator {
    private PlacementValidator() {}

    public static Map<String, PartSpec> index(List<PartSpec> specs) {
        Map<String, PartSpec> map = new LinkedHashMap<>();
        for (PartSpec s : specs) {
            if (map.putIfAbsent(s.id, s) != null)
                throw new IllegalArgumentException("Tipo de pieza repetido: " + s.id);
        }
        return map;
    }

    public static Geometry margin(PlacedPart p, PartSpec spec) {
        return spec.clearance > 0 ? p.polyPlaced.buffer(spec.clearance, 8) : p.polyPlaced;
    }

    public static boolean angleAllowed(PlacedPart p, PartSpec spec) {
        if (p.mirrored && !spec.mirrorAllowed) return false;
        int step = Math.max(1, spec.rotationStepDeg);
        double angle = ((p.angleDeg % 360.0) + 360.0) % 360.0;
        double n = Math.rint(angle / step);
        return Math.abs(angle - n * step) < 1e-6 || Math.abs(angle - 360.0) < 1e-6;
    }

    public static boolean canPlace(Polygon sheet, Map<String,PartSpec> specs,
                                   PlacedPart candidate, List<PlacedPart> already) {
        if (candidate == null || candidate.id == null || candidate.polyPlaced == null) return false;
        PartSpec spec = specs.get(candidate.id);
        if (spec == null || candidate.polyPlaced.isEmpty() || !candidate.polyPlaced.isValid()
                || candidate.polyPlaced.getArea() <= 0 || !angleAllowed(candidate, spec)) return false;
        Geometry clear = margin(candidate, spec);
        if (!clear.isValid() || !sheet.covers(clear)) return false;
        long count = 0;
        for (PlacedPart other : already) {
            if (other == null || other.polyPlaced == null) continue;
            if (other.id.equals(candidate.id)) count++;
            PartSpec otherSpec = specs.get(other.id);
            if (otherSpec == null) return false;
            Geometry otherClear = margin(other, otherSpec);
            // contacto tangencial permitido; intersección de interiores prohibida
            if (clear.intersects(otherClear) && !clear.touches(otherClear)) return false;
        }
        return count < Math.max(1, spec.qty);
    }

    public static List<PlacedPart> sanitize(Polygon sheet, Map<String, PartSpec> specs,
                                            List<PlacedPart> raw) {
        List<PlacedPart> valid = new ArrayList<>();
        if (raw != null) for (PlacedPart p : raw) {
            if (canPlace(sheet, specs, p, valid)) valid.add(p);
        }
        return valid;
    }

    public static Result validate(Polygon sheet, List<PartSpec> specs, List<PlacedPart> raw) {
        Map<String, PartSpec> index = index(specs);
        List<PlacedPart> valid = new ArrayList<>();
        int invalid = 0;
        if (raw != null) for (PlacedPart p : raw) {
            if (canPlace(sheet, index, p, valid)) valid.add(p);
            else invalid++;
        }
        return new Result(invalid == 0, invalid, valid.size());
    }

    public record Result(boolean valid, int invalidPieces, int validPieces) {}
}
