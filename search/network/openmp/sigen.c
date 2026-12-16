#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <errno.h>
#include <libgen.h>
#include <sys/stat.h>

#include "../../../utils/iniparser/src/iniparser.h"
#include "common.h"
#include "struct.h"

Detector_settings ifo[MAX_DETECTORS];

int main(int argc, char *argv[])
{

    Search_settings sett;
    Command_line_opts opts;
    dictionary *ini;
    struct stat buffer;
    char line[512];
    int i, k;

    if (argc != 2) {
        printf("Usage: %s <search.ini>\n", argv[0]);
        exit(EXIT_FAILURE);
    }
    if ((ini = iniparser_load(argv[1])) == NULL) {
        perror(argv[1]);
        exit(EXIT_FAILURE);
    }

    // [search] settings
    opts.band     = iniparser_getint(ini, "search:band", 0);
    opts.overlap  = iniparser_getdouble(ini, "search:overlap", 0.);
    opts.narrowdown = iniparser_getdouble(ini, "search:narrowdown", -1.);
    opts.gtype    = (char *)iniparser_getstring(ini, "grid:gtype", "");   // read_band_vlines: warning in allsky mode
    sett.nod      = iniparser_getint(ini, "search:nod", 0);
    sett.dt       = iniparser_getdouble(ini, "search:dt", -1.);

    // [injections] settings: the injections are written to inj_file, the file read by the search
    int use_amp = iniparser_getint(ini, "injections:use_amp", 1);
    const char *inj_file = iniparser_getstring(ini, "injections:inj_file", "");

    // [sigen] settings
    int    ninj      = iniparser_getint(ini, "sigen:ninj", 1);                  // number of injections
    double tref      = iniparser_getdouble(ini, "sigen:tref", -1.);             // reference time [GPS s]
    const char *seedstr = iniparser_getstring(ini, "sigen:seed", "");           // random seed, empty: /dev/urandom
    double tinband   = iniparser_getdouble(ini, "sigen:tinband", 0.);           // stay in band for +/- tinband [s] around tref
    double amp       = iniparser_getdouble(ini, "sigen:amp", 0.);               // h0 or SNR (use_amp)
    const char *noise_file = iniparser_getstring(ini, "sigen:noise_file", "");  // upper limits: noise files
    int    use_asd   = iniparser_getint(ini, "sigen:use_asd", 1);               // 1 - ASD files, 0 - PSD files
    const char *depth = iniparser_getstring(ini, "sigen:depth", "10 100");      // upper limits: Dmin Dmax
    int    namp      = iniparser_getint(ini, "sigen:namp", 8);                  // upper limits: number of amplitudes
    const char *vl_file = iniparser_getstring(ini, "sigen:vlines_file", "");    // band veto lines (vlinegen)

    // Checks
    int ul = strlen(noise_file) > 0;      // upper-limit mode
    double dmin, dmax;
    if (strlen(inj_file) == 0) {
        printf("[ERROR] inj_file must be set in [injections]: the injections are written there\n");
        exit(EXIT_FAILURE);
    }
    if (strlen(vl_file) == 0) {
        printf("[ERROR] vlines_file must be set in [sigen]: band veto lines file, e.g. written by ./vlinegen\n");
        exit(EXIT_FAILURE);
    }
    if (sett.nod <= 0 || sett.dt <= 0 || opts.band <= 0) {
        printf("[ERROR] band, nod and dt must be set in [search]\n");
        exit(EXIT_FAILURE);
    }
    if (tref < 0) {
        printf("[ERROR] tref (reference time of the signals, GPS s) must be set in [sigen]\n");
        exit(EXIT_FAILURE);
    }
    if (!ul && amp <= 0) {
        printf("[ERROR] amp (or noise_file for upper limits) must be set in [sigen]\n");
        exit(EXIT_FAILURE);
    }
    if (ul && !use_amp) {
        printf("[ERROR] upper limits give amplitudes h0: set use_amp = 1 in [injections]\n");
        exit(EXIT_FAILURE);
    }
    if (ul && (sscanf(depth, "%lf %lf", &dmin, &dmax) != 2 || dmin <= 0 || dmax <= dmin || namp < 2)) {
        printf("[ERROR] upper limits need depth = Dmin Dmax with 0 < Dmin < Dmax, and namp >= 2\n");
        exit(EXIT_FAILURE);
    }

    // Band settings
    double fdot_min, fdot_max;
    sett.fpo = fpo(opts.band, opts.overlap, sett.dt);
    sett.B = 0.5/sett.dt;
    sett.N = round(sett.nod*C_SIDDAY/sett.dt);
    get_fdot_range(sett.fpo, sett.dt, &fdot_min, &fdot_max);

    printf("Band %04d: f = [%f, %f] Hz, fdot = [%e, %e] Hz/s, t_ref = %f\n",
           opts.band, sett.fpo, sett.fpo + sett.B, -fdot_min, fdot_max, tref);

    // Lines in band, avoided by the injections: narrowdown (band edges) and veto lines, read as in
    // the search (read_band_vlines checks the narrowdown lines of the file against [search] narrowdown);
    // the widths already include the Doppler and spindown broadening
    if (opts.narrowdown < 0.) opts.narrowdown = (1. - opts.overlap)/2.;    // as in read_ini_file
    opts.narrowdown *= M_PI;
    opts.veto_flag = 1;          // all lines in sett.lines[0, nvlines_all_inband)
    sett.numlines_band = 0;
    if (opts.narrowdown < 0.5*M_PI) narrow_down_band(&sett, &opts);
    read_band_vlines(&sett, &opts, (char *)vl_file);

    // the injections are drawn until f at tref is outside all lines: the band must not be fully vetoed
    // (fraction of the band covered by all lines, narrowdown included)
    if (lines_veto_fraction(&sett, 0, sett.nvlines_all_inband) > 0.9999) {
        printf("[ERROR] band %04d is fully covered by the lines in %s: no injections possible\n", opts.band, vl_file);
        exit(EXIT_FAILURE);
    }
    int nvl = sett.nvlines_all_inband;
    double vl[MAXL][2];    // lines in Hz: f = fpo + B*x/pi
    for (i=0; i<nvl; i++) {
        vl[i][0] = sett.fpo + sett.B*sett.lines[i][0]/M_PI;
        vl[i][1] = sett.fpo + sett.B*sett.lines[i][1]/M_PI;
    }

    // Upper limits: band-averaged PSD of the network from the ASD or PSD files
    // 1/S_eff = sum_i < 1/S_i(f) >_band,   S_i = ASD_i^2 (use_asd = 1) or PSD_i (use_asd = 0)
    double Seff = 0;
    if (ul) {
        char *files = strdup(noise_file);
        double f, val, Sinv = 0;
        for (char *fname = strtok(files, ", "); fname; fname = strtok(NULL, ", ")) {
            FILE *data = fopen(fname, "r");
            double inv = 0;
            int nin = 0;
            if (data == NULL) {
                perror(fname);
                exit(EXIT_FAILURE);
            }
            while (fgets(line, sizeof(line), data))
                if (sscanf(line, "%lf %lf", &f, &val) == 2 && val > 0 &&
                    f >= sett.fpo && f <= sett.fpo + sett.B) {
                    inv += 1./(use_asd ? val*val : val);
                    nin++;
                }
            fclose(data);
            if (nin == 0) {
                printf("[ERROR] %s: no values in the band [%f, %f] Hz\n", fname, sett.fpo, sett.fpo + sett.B);
                exit(EXIT_FAILURE);
            }
            printf("%s: band-averaged ASD = %e 1/sqrt(Hz)\n", fname, sqrt(nin/inv));
            Sinv += inv/nin;
        }
        free(files);
        Seff = 1./Sinv;
        printf("Network band-averaged ASD sqrt(S_eff) = %e 1/sqrt(Hz)\n", sqrt(Seff));
    }

    // Random numbers, seeded once (the same seed gives the same signals in all files)
    long seed = atol(seedstr);
    if (strlen(seedstr) == 0) {
        unsigned short s;
        FILE *urandom = fopen("/dev/urandom", "r");
        if (urandom == NULL || fread(&s, sizeof(s), 1, urandom) != 1) {
            perror("/dev/urandom");
            exit(EXIT_FAILURE);
        }
        fclose(urandom);
        seed = s;
    }
    srand48(seed);
    printf("Random seed = %ld\n", seed);

    // Directory of inj_file (create it if missing)
    char *dir = strdup(inj_file);
    dirname(dir);
    if (stat(dir, &buffer) == -1) {
        if (errno != ENOENT || mkdir(dir, 0755) == -1) {
            perror(dir);
            exit(EXIT_FAILURE);
        }
    }
    free(dir);

    // Injection file: one file, namp blocks of ninj signals (upper limits) or one block (amp).
    // Never overwritten ("x": fails if the file exists): all segments of a search must use the same injections
    FILE *out = fopen(inj_file, "wx");
    if (out == NULL) {
        if (errno == EEXIST)
            printf("[ERROR] %s already exists, not overwritten: all segments must be searched with the same\n"
                   "        injections. Remove it to generate new injections.\n", inj_file);
        else
            perror(inj_file);
        exit(EXIT_FAILURE);
    }
    fprintf(out, "# sigen: band %04d, fpo %f, B %f, seed %ld, use_amp = %d, avoiding %d lines of %s\n",
            opts.band, sett.fpo, sett.B, seed, use_amp, nvl, vl_file);
    if (ul)
        fprintf(out, "# upper limits: %d amplitudes x %d signals, sqrt(S_eff) = %e (%s: %s)\n",
                namp, ninj, sqrt(Seff), use_asd ? "ASD" : "PSD", noise_file);
    fprintf(out, "# id t_ref %s f fdot ra dec iota psi phase\n", use_amp ? "amp" : "snr");

    for (k=0; k<(ul ? namp : 1); k++) {
        double D = 0, h0 = amp;
        if (ul) {
            // depths log-spaced from Dmax (weakest signals) to Dmin (strongest)
            D = dmax*pow(dmin/dmax, (double)k/(namp - 1));
            // Hardcoding to match the real data
            h0 = sqrt(Seff)*1e20/D;
            fprintf(out, "# amplitude %d of %d: depth D = %f, h0 = %e, ids %d - %d\n",
                    k + 1, namp, D, h0, k*ninj + 1, (k + 1)*ninj);
            printf("amplitude %d: D = %8.3f, h0 = %e, ids %d - %d\n", k + 1, D, h0, k*ninj + 1, (k + 1)*ninj);
        }

        // Signal parameters, drawn independently for every amplitude;
        for (i=0; i<ninj; i++) {
            Injection_params inj;
            inj.id = k*ninj + i + 1;
            inj.t_ref = tref;
            // frequency and spindown: f(t) = f + fdot*(t - tref) must stay in the band [fpo, fpo + B]
            // for +/- tinband seconds around tref (the data of all segments); f at tref must not be
            // in a line (narrowdown or veto)
            int bad;
            do {
                inj.f = sett.fpo + sett.B*drand48();
                inj.fdot = fdot_max - (fdot_min + fdot_max)*drand48();
                double df = fabs(inj.fdot)*tinband;    // f(t) in [f - df, f + df]
                bad = df > fmin(inj.f - sett.fpo, sett.fpo + sett.B - inj.f);
                for (int l=0; l<nvl && !bad; l++)
                    bad = inj.f >= vl[l][0] && inj.f <= vl[l][1];
            } while (bad);
            inj.ra    = 2.*M_PI*drand48();
            inj.dec   = asin(2.*drand48() - 1.);
            inj.iota  = acos(2.*drand48() - 1.);
            inj.psi   = 2.*M_PI*drand48();
            inj.phase = 2.*M_PI*drand48();

            fprintf(out, "%d %.6f %.6e %.16e %.16e %.16e %.16e %.16e %.16e %.16e\n",
                    inj.id, inj.t_ref, h0, inj.f, inj.fdot,
                    inj.ra, inj.dec, inj.iota, inj.psi, inj.phase);
        }
    }
    fclose(out);
    printf("%s: %d injections\n", inj_file, (ul ? namp : 1)*ninj);

    iniparser_freedict(ini);
    return 0;
}
