package org.tesis.nesting;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class PlacementValidatorTest {
    private final GeometryFactory gf = new GeometryFactory();
    private Polygon rectangle(double x0, double y0, double x1, double y1) {
        return gf.createPolygon(new Coordinate[]{new Coordinate(x0,y0), new Coordinate(x1,y0),
            new Coordinate(x1,y1), new Coordinate(x0,y1),new Coordinate(x0,y0)});
    }
    private PartSpec spec(int qty, int step, double clearance) {
        PartSpec s = new PartSpec();
        s.id="A"; s.poly=rectangle(0,0,4,4);s.qty=qty;
        s.rotationStepDeg=step;s.clearance=clearance;
        return s;
    }
    private PlacedPart placed(double x,double y, double angle) {
        PlacedPart p = new PlacedPart();
        p.id="A";p.polyPlaced=rectangle(x,y,x+4,y+4);
        p.angleDeg=angle;p.dx=x;p.dy=y;
        return p;
    }
    @Test void rejectsInsufficientClearance() {
        PartSpec spec=spec(2,10,1);
        Polygon sheet=rectangle(0,0,30,30);
        Map<String,PartSpec> specs=PlacementValidator.index(List.of(spec));
        assertTrue(PlacementValidator.canPlace(sheet,specs,placed(5,5,0),List.of()));
        assertFalse(PlacementValidator.canPlace(sheet,specs,placed(10,5,0),List.of(placed(5,5,0))));
        assertTrue(PlacementValidator.canPlace(sheet,specs,placed(11,5,0),List.of(placed(5,5,0))));
    }
    @Test void rejectsDisallowedAngleAndExtraCopies() {
        PartSpec spec=spec(2,10,0);
        Polygon sheet=rectangle(0,0,30,30);
        Map<String,PartSpec> specs=PlacementValidator.index(List.of(spec));
        assertFalse(PlacementValidator.canPlace(sheet,specs,placed(2,2,13),List.of()));
        assertFalse(PlacementValidator.canPlace(sheet,specs,placed(20,20,0),
                List.of(placed(2,2,0),placed(10,10,0))));
    }
    @Test void excludesHoleBySetDifference() {
        Polygon sheet=rectangle(0,0,30,30);
        Geometry cut=sheet.difference(rectangle(12,12,18,18));
        assertTrue(cut instanceof Polygon);
        PartSpec spec=spec(1,10,0);
        Map<String,PartSpec> specs=PlacementValidator.index(List.of(spec));
        assertFalse(PlacementValidator.canPlace((Polygon)cut,specs,placed(13,13,0),List.of()));
        assertTrue(PlacementValidator.canPlace((Polygon)cut,specs,placed(2,2,0),List.of()));
    }
}
