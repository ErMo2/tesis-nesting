package org.tesis.nesting;

/** Compatibilidad: toda calibración queda centralizada en ExperimentRunner. */
public class CalibrationRunner {
    public static void main(String[] args) throws Exception {
        if (args.length == 0) {
            ExperimentRunner.main(new String[]{"calibrate"});
        } else {
            ExperimentRunner.main(args);
        }
    }
}
