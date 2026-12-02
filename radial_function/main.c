/*
 * Generate 4-column horizon-regular complex Kerr radial wavefunction tables
 * (alpha, r, |R_reg|/R_max, arg R_reg) for the superradiant |211> axion cloud.
 *
 * Usage (run from the radial_function/ directory so source/ tables are found):
 *   ./build/radial <output_dir>
 *       Writes both production tables:
 *         <output_dir>/result_a=0.9375_l1m1.txt  (alpha = 0.10 .. 0.31)
 *         <output_dir>/result_a=0.99_l1m1.txt    (alpha = 0.30 .. 0.44)
 *   ./build/radial <spin> <mu_min> <mu_max> <output_path>
 *       Writes a single custom 4-column table to <output_path>.
 */

#include <stdio.h>
#include <stdlib.h>
#include "Axion_Radial.h"

int main(int argc, const char *argv[])
{
    if (argc == 2) {
        char path_low[1024], path_high[1024];
        snprintf(path_low, sizeof(path_low), "%s/result_a=0.9375_l1m1.txt", argv[1]);
        snprintf(path_high, sizeof(path_high), "%s/result_a=0.99_l1m1.txt", argv[1]);
        printf("Generating %s (a=0.9375, alpha=0.10..0.31)...\n", path_low);
        print_cable_complex(0.9375, 0.10, 0.31, path_low);
        printf("Generating %s (a=0.99, alpha=0.30..0.44)...\n", path_high);
        print_cable_complex(0.99, 0.30, 0.44, path_high);
        return 0;
    }
    if (argc == 5) {
        double spin = strtod(argv[1], NULL);
        double mu_min = strtod(argv[2], NULL);
        double mu_max = strtod(argv[3], NULL);
        print_cable_complex(spin, mu_min, mu_max, argv[4]);
        return 0;
    }
    fprintf(stderr, "Usage:\n"
                    "  %s <output_dir>\n"
                    "  %s <spin> <mu_min> <mu_max> <output_path>\n",
            argv[0], argv[0]);
    return 1;
}
