/*
 * Polar-code image transmission demo
 * - Input image -> grayscale -> bits -> Polar encoder -> BPSK/AWGN
 * - Decoders: SC, SCL, CRC-aided SCL (CA-SCL)
 * - No LLR-mismatch or design-SNR sweep scenarios
 *
 * Build (MSYS2 UCRT64; libpng required):
 *   gcc -std=c11 -O2 polar_image_decoders.c -lpng -lz -lm -o polar_image_decoders.exe
 *
 * Run:
 *   .\polar_image_decoders.exe [input_image] [EbNo_dB] [SCL_list_size]
 * Example:
 *   .\polar_image_decoders.exe image.png 3.0 8

 *   ./polar_image_decoders.exe ./flower_image.png 0.5 8
 *   ./polar_image_decoders.exe ./lena_image.png 0.5 8
 *   ./polar_image_decoders.exe ./landscape_image.png 0.5 8
 *
 * Sweep mode (performance curves; writes result/sweep_results.csv):
 *   ./polar_image_decoders.exe image.png sweep [snr_start snr_stop snr_step]
 *   ./polar_image_decoders.exe ./lena_image.png sweep 0 3.25 0.25
 *   Runs UNDECODED, SC, SCL(L=2,4,8) and CA-SCL(L=2,4,8) at every Eb/No point and records
 *   BER, FER, MAE, MSE, PSNR, SSIM and draws the graphs itself (pure C + libpng):
 *   result/plots/ber.png, fer.png, psnr.png, ssim.png, image_grid.png, result/summary_table.md
 *
 * Output files are written to ./result/:
 *   decoded_uncoded.png, decoded_sc.png, decoded_scl.png, decoded_ca_scl.png, comparison.png
 *
 * Notes:
 * - UNDECODED reference: the image bits go straight through BPSK/AWGN with hard decisions
 *   and no polar code. For equal energy per information bit, its noise variance is scaled
 *   by the actual code rate R=K/N (sigma2_uncoded = sigma2_coded * R).
 * - Image read/write uses the C libpng library; Python/Pillow are not used.
 * - PNG input images are converted to 8-bit grayscale before transmission.
 * - Common-random-noise comparison: decoders reuse the same standardized AWGN
 *   samples for each corresponding codeword index and coded-symbol index.
 * - SC/SCL carry up to K image bits per frame; CA-SCL carries up to K-8 image
 *   bits plus 8 CRC bits. Payload rates are intentionally not equalized.
 * - Only the naturally incomplete final frame is zero-initialized as needed.
 * - Maximum supported N=1024; GUI supplies runtime N and target R.
 * - CRC-8 parameters: poly=0x07, init=0x00, refin=false, refout=false, xorout=0x00.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <stdbool.h>
#include <time.h>
#include <stdint.h>
#include <errno.h>
#include <limits.h>
#include <png.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define N 1024                  /* storage capacity; runtime N is g_n */
#define K 1024                  /* storage capacity; runtime K is g_k */
#define DEPTH 10                /* maximum recursion depth, log2(1024) */
#define CRC_BITS 8
#define CA_PAYLOAD_BITS (g_k - CRC_BITS)
#define MAX_LIST_SIZE 16
#define DEFAULT_SNR_DB 3.0
#define DEFAULT_INPUT_IMAGE "image.png"
/* Fixed seed makes results reproducible and reuses identical standardized noise samples
   across SC, SCL, CA-SCL, and repeated SNR runs. */
#define COMMON_NOISE_SEED UINT64_C(0x6A09E667F3BCC909)
#define DEFAULT_RESULT_DIR "result"
static int g_n = 1024;
static int g_k = 512;
static int g_depth = 10;
static char g_result_dir[4096] = DEFAULT_RESULT_DIR;

#ifdef _WIN32
#include <direct.h>
#define MKDIR(path) _mkdir(path)
#else
#include <sys/stat.h>
#include <sys/types.h>
#define MKDIR(path) mkdir(path, 0755)
#endif

#define CODE_RATE ((double)g_k / (double)g_n)


static void make_result_path(char *out, size_t out_size, const char *relative_path) {
    if (!out || out_size == 0) return;
    const char *leaf = relative_path ? relative_path : "";
    size_t dir_len = strlen(g_result_dir);
    size_t leaf_len = strlen(leaf);
    if (dir_len + leaf_len + 2 > out_size) {
        out[0] = '\0';
        fprintf(stderr, "Output path is too long.\n");
        return;
    }
    memcpy(out, g_result_dir, dir_len);
    out[dir_len] = '/';
    memcpy(out + dir_len + 1, leaf, leaf_len + 1);
}

static bool valid_code_parameters(int n, double r, int *k_out, int *depth_out) {
    if (n < 64 || n > 1024 || (n & (n - 1)) != 0 || !isfinite(r) || r < 0.15 || r > 0.90)
        return false;
    int k = (int)lround((double)n * r);
    if (k <= CRC_BITS || k > n) return false;
    int depth = 0;
    for (int v = n; v > 1; v >>= 1) ++depth;
    if (k_out) *k_out = k;
    if (depth_out) *depth_out = depth;
    return true;
}


typedef struct {
    int width;
    int height;
    unsigned char *pixels;
} GrayImage;

typedef struct {
    long pixel_differences;
    double mae;
    double mse;
    double psnr;
    double ssim;
    unsigned int min_difference;
    unsigned int max_difference;
} ImageStats;

typedef struct {
    int index;
    double reliability;
} ReliabilityEntry;

/*
 * Each path stores LLRs and partial sums at every tree depth.
 * A branch copies only the state needed to continue decoding that bit path,
 * instead of copying the full arrays on every information-bit decision.
 */
typedef struct {
    double alpha[DEPTH + 1][N];
    uint8_t beta[DEPTH + 1][N];
    uint8_t u_hat[N];
    double metric;
} SCLPath;

static SCLPath path_pool[2][2 * MAX_LIST_SIZE];
static SCLPath *active_paths[MAX_LIST_SIZE];
static int active_pool_index = 0;
static uint64_t rng_state = 1;
static bool g_quiet = false; /* suppress per-100-block progress output (sweep mode) */
static int g_trial = 0;      /* noise realization index (sweep mode with several trials) */

/* ------------------------------------------------------------------------- */
/* Random numbers and AWGN                                                    */
/* ------------------------------------------------------------------------- */
static uint64_t xorshift64(void) {
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 7;
    rng_state ^= rng_state << 17;
    return rng_state;
}

static void seed_rng(void) {
    /* Trial 0 uses the fixed seed (reproducible). Further trials use other seeds, i.e.
       other noise realizations; all decoders of one trial still share the same noise. */
    rng_state = COMMON_NOISE_SEED ^ ((uint64_t)g_trial * UINT64_C(0x9E3779B97F4A7C15));
    if (rng_state == 0) rng_state = 1;
    if (g_trial > 0) {
        for (int i = 0; i < 32; ++i) (void)xorshift64();
    }
}

static double rand_uniform_open(void) {
    /* 53 random bits, in [0, 1). */
    return (double)(xorshift64() >> 11) * (1.0 / 9007199254740992.0);
}

static double gaussian_standard(void) {
    double u1, u2;
    do {
        u1 = rand_uniform_open();
    } while (u1 <= 1e-15);
    u2 = rand_uniform_open();
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

static double sigma2_from_ebno_db(double ebno_db) {
    double ebno_linear = pow(10.0, ebno_db / 10.0);
    /* BPSK, unit coded-bit energy, and code rate K/N. */
    return 1.0 / (2.0 * CODE_RATE * ebno_linear);
}

static void awgn_channel(const int *coded_bits, double sigma2, double *received) {
    double sigma = sqrt(sigma2);
    for (int i = 0; i < g_n; ++i) {
        double bpsk = coded_bits[i] ? -1.0 : 1.0; /* 0 -> +1, 1 -> -1 */
        received[i] = bpsk + sigma * gaussian_standard();
    }
}

static void compute_llr(const double *received, double sigma2, double *llr) {
    /* Matched LLR for BPSK over AWGN: log(P(y|0)/P(y|1)) = 2y/sigma^2. */
    for (int i = 0; i < g_n; ++i) llr[i] = 2.0 * received[i] / sigma2;
}

/* ------------------------------------------------------------------------- */
/* Gaussian-approximation construction of the information/frozen mask         */
/* ------------------------------------------------------------------------- */
static double phi(double x) {
    if (x <= 0.0) return 1.0;
    if (x <= 10.0) return exp(-0.4527 * pow(x, 0.86) + 0.0218);
    return sqrt(M_PI / x) * (1.0 - 10.0 / (7.0 * x)) * exp(-x / 4.0);
}

static double phi_inv(double y) {
    if (y >= 1.0) return 0.0;
    if (y < 1e-200) y = 1e-200;

    double low = 1e-6;
    double high = 1000.0;
    double mid = 0.0;
    for (int iter = 0; iter < 45; ++iter) {
        mid = (low + high) / 2.0;
        if (phi(mid) > y) low = mid;
        else high = mid;
    }
    return mid;
}

static int compare_reliability_desc(const void *lhs, const void *rhs) {
    const ReliabilityEntry *a = (const ReliabilityEntry *)lhs;
    const ReliabilityEntry *b = (const ReliabilityEntry *)rhs;
    if (a->reliability < b->reliability) return 1;
    if (a->reliability > b->reliability) return -1;
    return (a->index > b->index) - (a->index < b->index);
}

static void construct_frozen_mask(double sigma2, int *info_mask) {
    double mu[N];
    double natural_mu[N];
    ReliabilityEntry order[N];

    mu[0] = 2.0 / sigma2;
    for (int stage = 1; stage <= g_depth; ++stage) {
        int half = 1 << (stage - 1);
        for (int i = 0; i < half; ++i) {
            double old_mu = mu[i];
            mu[i] = phi_inv(1.0 - pow(1.0 - phi(old_mu), 2.0));
            mu[i + half] = 2.0 * old_mu;
        }
    }

    /* Convert the recursive construction order to natural bit-index order. */
    for (int i = 0; i < g_n; ++i) {
        int reversed = 0;
        for (int j = 0; j < g_depth; ++j) {
            if (i & (1 << j)) reversed |= 1 << (g_depth - 1 - j);
        }
        natural_mu[reversed] = mu[i];
    }

    for (int i = 0; i < g_n; ++i) {
        order[i].index = i;
        order[i].reliability = natural_mu[i];
        info_mask[i] = 0;
    }
    qsort(order, (size_t)g_n, sizeof(order[0]), compare_reliability_desc);
    for (int i = 0; i < g_k; ++i) info_mask[order[i].index] = 1;
}

/* ------------------------------------------------------------------------- */
/* Polar encoder                                                              */
/* ------------------------------------------------------------------------- */
static void polar_encode_recursive(const int *u, int *x, int length) {
    if (length == 1) {
        x[0] = u[0];
        return;
    }

    int half = length / 2;
    int v[N / 2];
    for (int i = 0; i < half; ++i) v[i] = u[i] ^ u[i + half];
    polar_encode_recursive(v, x, half);
    polar_encode_recursive(u + half, x + half, half);
}

static void build_u_from_info(const int *info_mask, const int *info_bits, int *u) {
    int info_pos = 0;
    for (int i = 0; i < g_n; ++i) {
        if (info_mask[i]) u[i] = info_bits[info_pos++];
        else u[i] = 0;
    }
}

static void extract_info_from_u(const int *info_mask, const uint8_t *u_hat, int *info_bits) {
    int info_pos = 0;
    for (int i = 0; i < g_n; ++i) {
        if (info_mask[i]) info_bits[info_pos++] = u_hat[i];
    }
}

/* ------------------------------------------------------------------------- */
/* SC / SCL / CA-SCL decoder                                                   */
/* ------------------------------------------------------------------------- */
static double f_llr(double a, double b) {
    double sign = ((a < 0.0) ^ (b < 0.0)) ? -1.0 : 1.0;
    double aa = fabs(a);
    double ab = fabs(b);
    double minimum = (aa < ab) ? aa : ab;
    return sign * minimum + log1p(exp(-fabs(a + b))) - log1p(exp(-fabs(a - b)));
}

static double softplus(double x) {
    if (x > 0.0) return x + log1p(exp(-x));
    return log1p(exp(x));
}

static double path_metric_increment(double llr, int bit) {
    /* Negative log-likelihood increment for this bit decision. */
    return softplus(bit ? llr : -llr);
}

static void clone_path_for_branch(const SCLPath *src, SCLPath *dst, int bit_index) {
    dst->metric = src->metric;
    if (bit_index > 0) {
        memcpy(dst->u_hat, src->u_hat, (size_t)bit_index * sizeof(dst->u_hat[0]));
    }

    /*
     * Preserve an ancestor's LLR vector only when this bit is in that node's
     * left half. Its alpha is still needed later to form the right-half g update.
     * If this bit is in the right half, that update has already been calculated.
     */
    for (int depth = 0; depth < g_depth; ++depth) {
        int node_len = g_n >> depth;
        int half = node_len / 2;
        int node_start = (bit_index / node_len) * node_len;
        if (bit_index - node_start < half) {
            memcpy(dst->alpha[depth] + node_start,
                   src->alpha[depth] + node_start,
                   (size_t)node_len * sizeof(dst->alpha[depth][0]));
        }
    }

    /* Copy completed left siblings' partial sums; they are needed by g updates. */
    for (int depth = 0; depth < g_depth; ++depth) {
        int node_len = g_n >> depth;
        int half = node_len / 2;
        int node_start = (bit_index / node_len) * node_len;
        if (bit_index - node_start >= half) {
            memcpy(dst->beta[depth + 1] + node_start,
                   src->beta[depth + 1] + node_start,
                   (size_t)half * sizeof(dst->beta[depth + 1][0]));
        }
    }
}

static void scl_decode_node(SCLPath **paths, int *list_size, int *pool_index,
                            int list_limit, const int *info_mask,
                            int depth, int start) {
    int length = g_n >> depth;

    if (length == 1) {
        for (int i = 0; i < *list_size; ++i) {
            SCLPath *path = paths[i];
            double leaf_llr = path->alpha[depth][start];

            if (!info_mask[start]) {
                /* Frozen bit: only u_i=0 is permitted, but its likelihood still matters. */
                path->u_hat[start] = 0;
                path->beta[depth][start] = 0;
                path->metric += path_metric_increment(leaf_llr, 0);
            }
        }

        if (!info_mask[start]) return;

        int old_size = *list_size;
        int candidate_count = 2 * old_size;
        int destination_pool = 1 - *pool_index;
        int candidate_order[2 * MAX_LIST_SIZE];
        int candidate_index = 0;

        for (int i = 0; i < old_size; ++i) {
            const SCLPath *src = paths[i];
            double leaf_llr = src->alpha[depth][start];
            for (int bit = 0; bit <= 1; ++bit) {
                SCLPath *dst = &path_pool[destination_pool][candidate_index];
                clone_path_for_branch(src, dst, start);
                dst->u_hat[start] = bit;
                dst->beta[depth][start] = bit;
                dst->metric += path_metric_increment(leaf_llr, bit);
                candidate_order[candidate_index] = candidate_index;
                ++candidate_index;
            }
        }

        /* Keep the lowest-metric paths. The list grows until list_limit is reached. */
        for (int i = 1; i < candidate_count; ++i) {
            int item = candidate_order[i];
            double item_metric = path_pool[destination_pool][item].metric;
            int j = i - 1;
            while (j >= 0 && path_pool[destination_pool][candidate_order[j]].metric > item_metric) {
                candidate_order[j + 1] = candidate_order[j];
                --j;
            }
            candidate_order[j + 1] = item;
        }

        *list_size = (candidate_count < list_limit) ? candidate_count : list_limit;
        for (int i = 0; i < *list_size; ++i) {
            paths[i] = &path_pool[destination_pool][candidate_order[i]];
        }
        *pool_index = destination_pool;
        return;
    }

    int half = length / 2;

    /* f update: LLRs for the left child. */
    for (int p = 0; p < *list_size; ++p) {
        SCLPath *path = paths[p];
        for (int i = 0; i < half; ++i) {
            double a = path->alpha[depth][start + i];
            double b = path->alpha[depth][start + half + i];
            path->alpha[depth + 1][start + i] = f_llr(a, b);
        }
    }

    scl_decode_node(paths, list_size, pool_index, list_limit, info_mask, depth + 1, start);

    /* g update: the left child's partial sums determine the right-child LLRs. */
    for (int p = 0; p < *list_size; ++p) {
        SCLPath *path = paths[p];
        for (int i = 0; i < half; ++i) {
            double a = path->alpha[depth][start + i];
            double b = path->alpha[depth][start + half + i];
            int partial_sum = path->beta[depth + 1][start + i];
            path->alpha[depth + 1][start + half + i] = b + (partial_sum ? -a : a);
        }
    }

    scl_decode_node(paths, list_size, pool_index, list_limit, info_mask, depth + 1, start + half);

    /* Combine child partial sums into the parent node's codeword partial sums. */
    for (int p = 0; p < *list_size; ++p) {
        SCLPath *path = paths[p];
        for (int i = 0; i < half; ++i) {
            path->beta[depth][start + i] =
                path->beta[depth + 1][start + i] ^ path->beta[depth + 1][start + half + i];
            path->beta[depth][start + half + i] = path->beta[depth + 1][start + half + i];
        }
    }
}

static int decode_list(const double *channel_llr, const int *info_mask,
                       int list_limit, int *decoded_list_size) {
    if (list_limit < 1) list_limit = 1;
    if (list_limit > MAX_LIST_SIZE) list_limit = MAX_LIST_SIZE;

    active_pool_index = 0;
    active_paths[0] = &path_pool[0][0];
    active_paths[0]->metric = 0.0;
    memcpy(active_paths[0]->alpha[0], channel_llr, (size_t)g_n * sizeof(channel_llr[0]));

    int list_size = 1;
    scl_decode_node(active_paths, &list_size, &active_pool_index,
                    list_limit, info_mask, 0, 0);

    /* Frozen-bit metric updates can change ordering; normalize the final list. */
    for (int i = 1; i < list_size; ++i) {
        SCLPath *item = active_paths[i];
        int j = i - 1;
        while (j >= 0 && active_paths[j]->metric > item->metric) {
            active_paths[j + 1] = active_paths[j];
            --j;
        }
        active_paths[j + 1] = item;
    }

    if (decoded_list_size) *decoded_list_size = list_size;
    return list_size;
}

/* ------------------------------------------------------------------------- */
/* CRC-8 for CA-SCL                                                           */
/* ------------------------------------------------------------------------- */
static uint8_t crc8_bits(const int *bits, int bit_count) {
    uint8_t crc = 0x00;
    for (int i = 0; i < bit_count; ++i) {
        uint8_t feedback = (uint8_t)(((crc >> 7) & 1U) ^ (bits[i] & 1));
        crc = (uint8_t)(crc << 1);
        if (feedback) crc ^= 0x07;
    }
    return crc;
}

static void append_crc8(int *info_bits, int payload_bit_count) {
    uint8_t crc = crc8_bits(info_bits, payload_bit_count);
    for (int i = 0; i < CRC_BITS; ++i) {
        info_bits[payload_bit_count + i] = (crc >> (7 - i)) & 1U;
    }
}

static bool crc8_check_info(const int *info_bits) {
    uint8_t expected = crc8_bits(info_bits, CA_PAYLOAD_BITS);
    uint8_t received = 0;
    for (int i = 0; i < CRC_BITS; ++i) {
        received = (uint8_t)((received << 1) | (info_bits[CA_PAYLOAD_BITS + i] & 1));
    }
    return expected == received;
}

/* ------------------------------------------------------------------------- */
/* Image I/O                                                                  */
/* ------------------------------------------------------------------------- */
static void ensure_result_dir(void) {
    if (MKDIR(g_result_dir) != 0 && errno != EEXIST) {
        fprintf(stderr, "Warning: could not create '%s' (errno=%d).\n", g_result_dir, errno);
    }
}

static void free_gray_image(GrayImage *image) {
    if (image && image->pixels) free(image->pixels);
    if (image) {
        image->pixels = NULL;
        image->width = 0;
        image->height = 0;
    }
}

/* Read a PNG and convert it to 8-bit grayscale using libpng's simplified API.
 * This accepts grayscale, RGB/RGBA, palette, and other PNG input types supported
 * by libpng; alpha is discarded when producing the grayscale image. */
static bool read_png_gray(const char *path, GrayImage *image) {
    if (!path || !image) return false;
    image->width = 0;
    image->height = 0;
    image->pixels = NULL;

    png_image png;
    memset(&png, 0, sizeof(png));
    png.version = PNG_IMAGE_VERSION;

    if (!png_image_begin_read_from_file(&png, path)) {
        fprintf(stderr, "Could not read PNG '%s': %s\n", path, png.message);
        png_image_free(&png);
        return false;
    }

    if (png.width == 0 || png.height == 0 ||
        png.width > (png_uint_32)INT_MAX || png.height > (png_uint_32)INT_MAX) {
        fprintf(stderr, "Invalid or unsupported PNG dimensions: %s\n", path);
        png_image_free(&png);
        return false;
    }

    png.format = PNG_FORMAT_GRAY;
    png_alloc_size_t byte_count = PNG_IMAGE_SIZE(png);
    if (byte_count == 0 || (uintmax_t)byte_count > (uintmax_t)SIZE_MAX) {
        fprintf(stderr, "PNG is too large to load: %s\n", path);
        png_image_free(&png);
        return false;
    }

    unsigned char *pixels = (unsigned char *)malloc((size_t)byte_count);
    if (!pixels) {
        fprintf(stderr, "Could not allocate %zu bytes for PNG pixels.\n", (size_t)byte_count);
        png_image_free(&png);
        return false;
    }

    if (!png_image_finish_read(&png, NULL, pixels, 0, NULL)) {
        fprintf(stderr, "Could not decode PNG '%s': %s\n", path, png.message);
        free(pixels);
        png_image_free(&png);
        return false;
    }

    image->width = (int)png.width;
    image->height = (int)png.height;
    image->pixels = pixels;
    png_image_free(&png);
    return true;
}

/* Save an 8-bit grayscale image to PNG using libpng. */
static bool write_png_gray(const char *path, const GrayImage *image) {
    if (!path || !image || !image->pixels || image->width <= 0 || image->height <= 0) {
        fprintf(stderr, "Invalid image passed to PNG writer.\n");
        return false;
    }

    png_image png;
    memset(&png, 0, sizeof(png));
    png.version = PNG_IMAGE_VERSION;
    png.width = (png_uint_32)image->width;
    png.height = (png_uint_32)image->height;
    png.format = PNG_FORMAT_GRAY;

    if (!png_image_write_to_file(&png, path, 0, image->pixels, 0, NULL)) {
        fprintf(stderr, "Could not write PNG '%s': %s\n", path, png.message);
        png_image_free(&png);
        return false;
    }
    png_image_free(&png);
    return true;
}

/* Shrink an image (area averaging, aspect ratio kept) so that its longer side is at most
 * max_side pixels. The simulation time grows with the number of pixels, so large photos
 * should be reduced first. max_side <= 0 keeps the original size. */
static bool resize_gray_to_fit(GrayImage *image, int max_side) {
    int w = image->width, h = image->height;
    if (max_side <= 0 || (w <= max_side && h <= max_side)) return true;

    double scale = (double)max_side / (double)((w > h) ? w : h);
    int nw = (int)lround(w * scale), nh = (int)lround(h * scale);
    if (nw < 1) nw = 1;
    if (nh < 1) nh = 1;

    unsigned char *out = (unsigned char *)malloc((size_t)nw * (size_t)nh);
    if (!out) {
        fprintf(stderr, "Could not allocate resized image.\n");
        return false;
    }
    for (int y = 0; y < nh; ++y) {
        int y0 = (int)((long)y * h / nh);
        int y1 = (int)(((long)(y + 1) * h + nh - 1) / nh);
        if (y1 > h) y1 = h;
        if (y1 <= y0) y1 = y0 + 1;
        for (int x = 0; x < nw; ++x) {
            int x0 = (int)((long)x * w / nw);
            int x1 = (int)(((long)(x + 1) * w + nw - 1) / nw);
            if (x1 > w) x1 = w;
            if (x1 <= x0) x1 = x0 + 1;
            unsigned long sum = 0, count = 0;
            for (int yy = y0; yy < y1; ++yy)
                for (int xx = x0; xx < x1; ++xx) {
                    sum += image->pixels[(size_t)yy * (size_t)w + (size_t)xx];
                    ++count;
                }
            out[(size_t)y * (size_t)nw + (size_t)x] = (unsigned char)((sum + count / 2) / count);
        }
    }
    free(image->pixels);
    image->pixels = out;
    image->width = nw;
    image->height = nh;
    return true;
}

/* Minimal 5x7 uppercase bitmap font for labels in the comparison montage. */
typedef struct {
    char ch;
    uint8_t rows[7];
} TinyGlyph;

static const TinyGlyph tiny_font[] = {
    {'A', {14,17,17,31,17,17,17}},
    {'B', {30,17,17,30,17,17,30}},
    {'C', {14,17,16,16,16,17,14}},
    {'G', {14,17,16,23,17,17,15}},
    {'I', {31,4,4,4,4,4,31}},
    {'L', {16,16,16,16,16,16,31}},
    {'N', {17,25,25,21,19,19,17}},
    {'O', {14,17,17,17,17,17,14}},
    {'R', {30,17,17,30,20,18,17}},
    {'S', {15,16,16,14,1,1,30}},
    {'-', {0,0,0,31,0,0,0}},
    {'U', {17,17,17,17,17,17,14}},
    {'D', {30,17,17,17,17,17,30}},
    {'E', {31,16,16,30,16,16,31}}
};

static uint8_t tiny_glyph_row(char ch, int row) {
    size_t glyph_count = sizeof(tiny_font) / sizeof(tiny_font[0]);
    for (size_t i = 0; i < glyph_count; ++i) {
        if (tiny_font[i].ch == ch) return tiny_font[i].rows[row];
    }
    return 0;
}

static void draw_tiny_text(GrayImage *image, int x, int y, const char *text, int scale) {
    for (size_t i = 0; text[i] != '\0'; ++i) {
        for (int row = 0; row < 7; ++row) {
            uint8_t bits = tiny_glyph_row(text[i], row);
            for (int col = 0; col < 5; ++col) {
                if (!(bits & (uint8_t)(1U << (4 - col)))) continue;
                for (int sy = 0; sy < scale; ++sy) {
                    for (int sx = 0; sx < scale; ++sx) {
                        int px = x + ((int)i * 6 + col) * scale + sx;
                        int py = y + row * scale + sy;
                        if (px >= 0 && py >= 0 && px < image->width && py < image->height)
                            image->pixels[(size_t)py * (size_t)image->width + (size_t)px] = 0;
                    }
                }
            }
        }
    }
}

static bool create_comparison_image(const char *input_path, const char *uncoded_path,
                                    const char *sc_path, const char *scl_path,
                                    const char *ca_path, const char *output_path) {
    enum { PANELS = 5, GRID_COLS = 3, GRID_ROWS = 2 };
    const char *paths[PANELS] = {input_path, uncoded_path, sc_path, scl_path, ca_path};
    const char *labels[PANELS] = {"ORIGINAL", "UNDECODED", "SC", "SCL", "CA-SCL"};
    GrayImage images[PANELS] = {{0,0,NULL},{0,0,NULL},{0,0,NULL},{0,0,NULL},{0,0,NULL}};
    GrayImage montage = {0, 0, NULL};
    bool ok = false;

    for (int i = 0; i < PANELS; ++i) {
        if (!read_png_gray(paths[i], &images[i])) {
            fprintf(stderr, "Could not load comparison image: %s\n", paths[i]);
            goto cleanup;
        }
        if (i > 0 && (images[i].width != images[0].width ||
                      images[i].height != images[0].height)) {
            fprintf(stderr, "Comparison images have different dimensions.\n");
            goto cleanup;
        }
    }

    {
        const int pad = 16;
        const int label_height = 42;
        int panel_width = images[0].width;
        int min_label_width = 9 * 6 * 4 + 8; /* longest label: UNDECODED, 4x font */
        if (panel_width < min_label_width) panel_width = min_label_width;
        if (panel_width > (INT_MAX - (GRID_COLS + 1) * pad) / GRID_COLS ||
            images[0].height > (INT_MAX - (GRID_ROWS + 1) * pad - GRID_ROWS * label_height) / GRID_ROWS) {
            fprintf(stderr, "Image dimensions are too large for comparison montage.\n");
            goto cleanup;
        }

        montage.width = GRID_COLS * panel_width + (GRID_COLS + 1) * pad;
        montage.height = GRID_ROWS * (images[0].height + label_height) + (GRID_ROWS + 1) * pad;
        size_t montage_size = (size_t)montage.width * (size_t)montage.height;
        if (montage_size / (size_t)montage.width != (size_t)montage.height) {
            fprintf(stderr, "Comparison montage is too large.\n");
            goto cleanup;
        }
        montage.pixels = (unsigned char *)malloc(montage_size);
        if (!montage.pixels) {
            fprintf(stderr, "Could not allocate comparison montage.\n");
            goto cleanup;
        }
        memset(montage.pixels, 255, montage_size);

        for (int i = 0; i < PANELS; ++i) {
            int col = i % GRID_COLS;
            int row = i / GRID_COLS;
            int panel_x = pad + col * (panel_width + pad);
            int panel_y = pad + row * (images[0].height + label_height + pad);
            draw_tiny_text(&montage, panel_x + 4, panel_y + 5, labels[i], 4);
            int image_x = panel_x + (panel_width - images[i].width) / 2;
            int image_y = panel_y + label_height;
            for (int y = 0; y < images[i].height; ++y) {
                unsigned char *dst = montage.pixels + (size_t)(image_y + y) * (size_t)montage.width + (size_t)image_x;
                const unsigned char *src = images[i].pixels + (size_t)y * (size_t)images[i].width;
                memcpy(dst, src, (size_t)images[i].width);
            }
        }
        ok = write_png_gray(output_path, &montage);
    }

cleanup:
    free_gray_image(&montage);
    for (int i = 0; i < PANELS; ++i) free_gray_image(&images[i]);
    if (!ok) fprintf(stderr, "Could not create comparison image.\n");
    return ok;
}

static void bytes_to_bits_msb(const unsigned char *bytes, size_t byte_count, int *bits) {
    for (size_t i = 0; i < byte_count; ++i) {
        for (int b = 0; b < 8; ++b) bits[i * 8 + (size_t)b] = (bytes[i] >> (7 - b)) & 1;
    }
}

static void bits_to_bytes_msb(const int *bits, size_t byte_count, unsigned char *bytes) {
    for (size_t i = 0; i < byte_count; ++i) {
        unsigned char value = 0;
        for (int b = 0; b < 8; ++b) value = (unsigned char)((value << 1) | (bits[i * 8 + (size_t)b] & 1));
        bytes[i] = value;
    }
}

/* Mean SSIM: 7x7 uniform window, stride 1, K1=0.01, K2=0.03, L=255, sample
 * covariance (same definition as skimage.metrics.structural_similarity with
 * win_size=7, gaussian_weights=False). Only windows fully inside the image are used. */
static double compute_ssim(const GrayImage *a, const GrayImage *b) {
    const int win = 7;
    const double c1 = (0.01 * 255.0) * (0.01 * 255.0);
    const double c2 = (0.03 * 255.0) * (0.03 * 255.0);
    const double np = (double)(win * win);
    const double cov_norm = np / (np - 1.0);
    if (a->width < win || a->height < win) return NAN;

    double total = 0.0;
    long windows = 0;
    for (int y = 0; y + win <= a->height; ++y) {
        for (int x = 0; x + win <= a->width; ++x) {
            double sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0;
            for (int j = 0; j < win; ++j) {
                const unsigned char *pa = a->pixels + (size_t)(y + j) * (size_t)a->width + (size_t)x;
                const unsigned char *pb = b->pixels + (size_t)(y + j) * (size_t)b->width + (size_t)x;
                for (int i = 0; i < win; ++i) {
                    double va = pa[i], vb = pb[i];
                    sa += va; sb += vb;
                    saa += va * va; sbb += vb * vb; sab += va * vb;
                }
            }
            double ma = sa / np, mb = sb / np;
            double va = cov_norm * (saa / np - ma * ma);
            double vb = cov_norm * (sbb / np - mb * mb);
            double vab = cov_norm * (sab / np - ma * mb);
            total += ((2.0 * ma * mb + c1) * (2.0 * vab + c2)) /
                     ((ma * ma + mb * mb + c1) * (va + vb + c2));
            ++windows;
        }
    }
    return windows ? total / (double)windows : NAN;
}

static ImageStats compare_images(const GrayImage *original, const GrayImage *decoded) {
    ImageStats stats = {0, 0.0, 0.0, 0.0, 1.0, 255U, 0U};
    size_t count = (size_t)original->width * (size_t)original->height;
    for (size_t i = 0; i < count; ++i) {
        int delta = (int)original->pixels[i] - (int)decoded->pixels[i];
        unsigned int abs_delta = (unsigned int)abs(delta);
        if (abs_delta != 0) ++stats.pixel_differences;
        stats.mae += abs_delta;
        stats.mse += (double)delta * (double)delta;
        if (abs_delta < stats.min_difference) stats.min_difference = abs_delta;
        if (abs_delta > stats.max_difference) stats.max_difference = abs_delta;
    }
    if (count > 0) {
        stats.mae /= (double)count;
        stats.mse /= (double)count;
    }
    stats.psnr = (stats.mse > 0.0) ? 10.0 * log10((255.0 * 255.0) / stats.mse) : INFINITY;
    if (stats.pixel_differences == 0) stats.min_difference = 0;
    stats.ssim = (stats.pixel_differences == 0) ? 1.0 : compute_ssim(original, decoded);
    return stats;
}

/* ------------------------------------------------------------------------- */
/* Image transmission through each decoder                                    */
/* ------------------------------------------------------------------------- */
typedef enum {
    DECODER_SC = 0,
    DECODER_SCL = 1,
    DECODER_CA_SCL = 2,
    DECODER_UNCODED = 3   /* no channel code: BPSK bits straight through the channel */
} DecoderType;

static const char *decoder_name(DecoderType decoder) {
    switch (decoder) {
        case DECODER_SC: return "SC";
        case DECODER_SCL: return "SCL";
        case DECODER_CA_SCL: return "CA-SCL";
        case DECODER_UNCODED: return "Undecoded";
        default: return "Unknown";
    }
}

/*
 * Uncoded reference: every image bit is sent as one BPSK symbol and hard-decided
 * at the receiver (no polar code, no decoder).
 * Equal-energy rule: the coded link spends N symbols of energy Es on K information
 * bits, i.e. Eb = Es / R with actual R = K/N. For the uncoded link to use the
 * same energy per information bit, each uncoded symbol carries Eb = 2*Es, which is
 * the same as adding HALF of the noise variance used by the coded link:
 *   sigma2_undecoded = sigma2_coded * R = 1 / (2 * Eb/No).
 * The same Gaussian stream (same seed) is used, so the first 1024 samples are the
 * ones the coded frames see in their first codeword.
 * Frame error = any wrong bit inside a group of K consecutive image bits
 * (the SC/SCL payload size), so FER is comparable with the coded decoders.
 */
/* ------------------------------------------------------------------------- */
/* Live view: while an image is being transmitted/decoded, the partly decoded     */
/* picture is written to <result>/live_frame.png (+ live_info.txt) a few times a  */
/* second so the GUI can show how the image is recovered block by block.          */
/* Pixels that are not decoded yet are mid-gray.                                  */
/* ------------------------------------------------------------------------- */
static clock_t g_live_last = 0;

static void live_publish(const char *name, const GrayImage *shape, const unsigned char *pixels,
                         size_t done_pixels, size_t total_pixels, long bit_errors, bool force) {
    if (g_quiet) return;
    clock_t now = clock();
    if (!force && (now - g_live_last) < (clock_t)(0.12 * CLOCKS_PER_SEC)) return;
    g_live_last = now;

    unsigned char *buf = (unsigned char *)malloc(total_pixels);
    if (!buf) return;
    if (done_pixels > total_pixels) done_pixels = total_pixels;
    memcpy(buf, pixels, done_pixels);
    memset(buf + done_pixels, 128, total_pixels - done_pixels);
    GrayImage live = {shape->width, shape->height, buf};

    char tmp[4200], fin[4200], info_tmp[4200], info_fin[4200];
    make_result_path(tmp, sizeof(tmp), "live_frame.tmp.png");
    make_result_path(fin, sizeof(fin), "live_frame.png");
    make_result_path(info_tmp, sizeof(info_tmp), "live_info.tmp.txt");
    make_result_path(info_fin, sizeof(info_fin), "live_info.txt");
    if (tmp[0] && write_png_gray(tmp, &live)) {
        remove(fin);
        rename(tmp, fin);
    }
    FILE *f = fopen(info_tmp, "w");
    if (f) {
        fprintf(f, "%s %zu %zu %ld\n", name, done_pixels, total_pixels, bit_errors);
        fclose(f);
        remove(info_fin);
        rename(info_tmp, info_fin);
    }
    free(buf);
}

static bool transmit_uncoded_image(const GrayImage *source, double snr_db,
                                   GrayImage *decoded, long *bit_errors_out,
                                   long *frame_errors_out, long *frames_out) {
    size_t pixel_count = (size_t)source->width * (size_t)source->height;
    double sigma = sqrt(sigma2_from_ebno_db(snr_db) * CODE_RATE);
    long bit_errors = 0, frame_errors = 0, frames = 0;
    size_t in_frame = 0;
    bool frame_bad = false;

    seed_rng();
    decoded->pixels = (unsigned char *)malloc(pixel_count);
    if (!decoded->pixels) {
        fprintf(stderr, "Could not allocate decoded image pixels.\n");
        return false;
    }
    decoded->width = source->width;
    decoded->height = source->height;

    for (size_t i = 0; i < pixel_count; ++i) {
        unsigned char in = source->pixels[i];
        unsigned char out = 0;
        for (int b = 0; b < 8; ++b) {
            int bit = (in >> (7 - b)) & 1;
            double y = (bit ? -1.0 : 1.0) + sigma * gaussian_standard(); /* 0 -> +1, 1 -> -1 */
            int hat = (y < 0.0) ? 1 : 0;
            out = (unsigned char)((out << 1) | (unsigned)hat);
            if (hat != bit) { ++bit_errors; frame_bad = true; }
            if (++in_frame == (size_t)g_k) {
                ++frames;
                if (frame_bad) ++frame_errors;
                frame_bad = false;
                in_frame = 0;
            }
        }
        decoded->pixels[i] = out;
        live_publish("UNDECODED", source, decoded->pixels, i + 1, pixel_count, bit_errors, false);
    }
    live_publish("UNDECODED", source, decoded->pixels, pixel_count, pixel_count, bit_errors, true);
    if (in_frame > 0) {
        ++frames;
        if (frame_bad) ++frame_errors;
    }

    if (bit_errors_out) *bit_errors_out = bit_errors;
    if (frame_errors_out) *frame_errors_out = frame_errors;
    if (frames_out) *frames_out = frames;
    return true;
}

static bool transmit_decode_image(const GrayImage *source, const int *info_mask,
                                  DecoderType decoder, int list_limit, double snr_db,
                                  GrayImage *decoded, long *bit_errors_out,
                                  long *crc_pass_out, long *crc_fail_out,
                                  long *frame_errors_out, long *frames_out) {
    if (decoder == DECODER_UNCODED) {
        if (crc_pass_out) *crc_pass_out = 0;
        if (crc_fail_out) *crc_fail_out = 0;
        return transmit_uncoded_image(source, snr_db, decoded, bit_errors_out,
                                      frame_errors_out, frames_out);
    }

    size_t pixel_count = (size_t)source->width * (size_t)source->height;
    if (pixel_count > SIZE_MAX / 8U) return false;
    size_t input_bit_count = pixel_count * 8U;
    if (input_bit_count > SIZE_MAX / sizeof(int)) return false;

    /* Preserve each decoder's real payload capacity:
       SC/SCL: up to K image bits per frame.
       CA-SCL: up to K-CRC_BITS image bits plus CRC-8.
       Do not insert 8 alignment/padding bits into SC/SCL payloads.
       A final incomplete frame is zero-initialized only because the codeword
       input has a fixed K-bit information vector. */
    const size_t block_payload = (decoder == DECODER_CA_SCL)
                               ? (size_t)CA_PAYLOAD_BITS
                               : (size_t)g_k;

    /* Restart the same Gaussian sequence for each decoder. Thus, codeword
       frame b and symbol i reuse the same standardized AWGN sample across
       SC/SCL/CA-SCL, while their payload block sizes remain different. */
    seed_rng();

    int *input_bits = (int *)malloc(input_bit_count * sizeof(int));
    int *decoded_bits = (int *)calloc(input_bit_count, sizeof(int));
    if (!input_bits || !decoded_bits) {
        fprintf(stderr, "Could not allocate image bit buffers.\n");
        free(input_bits);
        free(decoded_bits);
        return false;
    }
    bytes_to_bits_msb(source->pixels, pixel_count, input_bits);

    unsigned char *live_px = (unsigned char *)calloc(pixel_count, 1);
    size_t live_done_bytes = 0;
    long live_bit_errors = 0;
    if (!live_px) { free(input_bits); free(decoded_bits); return false; }

    double sigma2 = sigma2_from_ebno_db(snr_db);
    long crc_pass = 0;
    long crc_fail = 0;
    long frame_errors = 0;
    size_t block_number = 0;

    for (size_t offset = 0; offset < input_bit_count; offset += block_payload, ++block_number) {
        int info_bits[K] = {0};
        int u[N];
        int x[N];
        double received[N];
        double channel_llr[N];
        int list_size = 0;

        size_t remaining = input_bit_count - offset;
        size_t copy_count = remaining < block_payload ? remaining : block_payload;
        for (size_t i = 0; i < copy_count; ++i) info_bits[i] = input_bits[offset + i];
        if (decoder == DECODER_CA_SCL) append_crc8(info_bits, CA_PAYLOAD_BITS);

        build_u_from_info(info_mask, info_bits, u);
        polar_encode_recursive(u, x, g_n);
        awgn_channel(x, sigma2, received);
        compute_llr(received, sigma2, channel_llr);

        int limit = (decoder == DECODER_SC) ? 1 : list_limit;
        decode_list(channel_llr, info_mask, limit, &list_size);

        int chosen_index = 0;
        int chosen_info[K];
        if (decoder == DECODER_CA_SCL) {
            bool found_crc_valid = false;
            int candidate_info[K];
            /* List paths are ordered by metric. Select the first CRC-valid path. */
            for (int p = 0; p < list_size; ++p) {
                extract_info_from_u(info_mask, active_paths[p]->u_hat, candidate_info);
                if (crc8_check_info(candidate_info)) {
                    chosen_index = p;
                    found_crc_valid = true;
                    break;
                }
            }
            if (found_crc_valid) ++crc_pass;
            else ++crc_fail; /* Fall back to the lowest-metric path if all CRCs fail. */
        }

        extract_info_from_u(info_mask, active_paths[chosen_index]->u_hat, chosen_info);
        bool frame_has_error = false;
        for (size_t i = 0; i < copy_count; ++i) {
            decoded_bits[offset + i] = chosen_info[i];
            if (chosen_info[i] != info_bits[i]) frame_has_error = true;
        }
        if (frame_has_error) ++frame_errors; /* FER: any wrong payload bit in this frame */

        {
            size_t done_bits = offset + copy_count;
            size_t done_px = done_bits / 8U;
            for (size_t b = live_done_bytes * 8U; b < done_px * 8U; ++b) { /* bits -> bytes */
                size_t px = b / 8U;
                live_px[px] = (unsigned char)((live_px[px] << 1) | (unsigned)decoded_bits[b]);
            }
            live_done_bytes = done_px;
            for (size_t i = 0; i < copy_count; ++i)
                if (decoded_bits[offset + i] != input_bits[offset + i]) ++live_bit_errors;
            live_publish(decoder_name(decoder), source, live_px, done_px, pixel_count,
                         live_bit_errors, false);
        }
        if (!g_quiet && (block_number + 1U) % 100U == 0U) {
            printf("  %s: processed %zu blocks\n", decoder_name(decoder), block_number + 1U);
        }
    }

    live_publish(decoder_name(decoder), source, live_px, live_done_bytes, pixel_count, live_bit_errors, true);
    free(live_px);
    decoded->width = source->width;
    decoded->height = source->height;
    decoded->pixels = (unsigned char *)malloc(pixel_count);
    if (!decoded->pixels) {
        fprintf(stderr, "Could not allocate decoded image pixels.\n");
        free(input_bits);
        free(decoded_bits);
        return false;
    }
    bits_to_bytes_msb(decoded_bits, pixel_count, decoded->pixels);

    long bit_errors = 0;
    for (size_t i = 0; i < input_bit_count; ++i) {
        if (input_bits[i] != decoded_bits[i]) ++bit_errors;
    }
    if (bit_errors_out) *bit_errors_out = bit_errors;
    if (crc_pass_out) *crc_pass_out = crc_pass;
    if (crc_fail_out) *crc_fail_out = crc_fail;
    if (frame_errors_out) *frame_errors_out = frame_errors;
    if (frames_out) *frames_out = (long)block_number;

    free(input_bits);
    free(decoded_bits);
    return true;
}

static bool save_decoder_output(const GrayImage *source, const char *input_path,
                                DecoderType decoder, int list_limit,
                                const int *info_mask, double snr_db,
                                const char *output_png) {
    GrayImage decoded = {0, 0, NULL};
    long bit_errors = 0;
    long crc_pass = 0, crc_fail = 0;
    long frame_errors = 0, frames = 0;

    printf("\n=== %s image transmission ===\n", decoder_name(decoder));
    if (decoder == DECODER_UNCODED) {
        printf("Eb/No: %.2f dB | Undecoded, noise variance scaled by actual code rate R=%.5f\n", snr_db, CODE_RATE);
    } else {
        printf("Eb/No: %.2f dB | N=%d, K=%d (R=%.4f) | SC list=1, SCL list=%d\n",
               snr_db, g_n, g_k, CODE_RATE, list_limit);
    }
    if (!transmit_decode_image(source, info_mask, decoder, list_limit, snr_db,
                               &decoded, &bit_errors, &crc_pass, &crc_fail,
                               &frame_errors, &frames)) {
        free_gray_image(&decoded);
        return false;
    }

    bool saved = write_png_gray(output_png, &decoded);

    if (saved) {
        ImageStats stats = compare_images(source, &decoded);
        size_t pixel_count = (size_t)source->width * (size_t)source->height;
        size_t total_bits = pixel_count * 8U;
        printf("Output: %s\n", output_png);
        printf("Bit errors: %ld / %zu (BER=%.6e)\n", bit_errors, total_bits,
               total_bits ? (double)bit_errors / (double)total_bits : 0.0);
        printf("Frame errors: %ld / %ld (FER=%.6e)\n", frame_errors, frames,
               frames ? (double)frame_errors / (double)frames : 0.0);
        printf("Changed pixels: %ld / %zu\n", stats.pixel_differences, pixel_count);
        printf("MAE=%.6f, MSE=%.6f, SSIM=%.6f, PSNR=", stats.mae, stats.mse, stats.ssim);
        if (isfinite(stats.psnr)) printf("%.4f dB\n", stats.psnr);
        else printf("infinite (identical image)\n");
        if (decoder == DECODER_CA_SCL) {
            printf("CRC-valid frames: %ld | fallback frames (no CRC-valid path): %ld\n",
                   crc_pass, crc_fail);
        }
    }

    free_gray_image(&decoded);
    (void)input_path;
    return saved;
}

/* ------------------------------------------------------------------------- */
/* Sweep configuration, result storage                                         */
/* ------------------------------------------------------------------------- */
typedef struct {
    unsigned char r, g, b;
} Rgb;

typedef struct {
    DecoderType type;
    int list_size;
    const char *label;
    Rgb color;
    int dash;      /* 0 = solid line, otherwise dash length in pixels */
    int marker;    /* 0 circle, 1 square, 2 triangle, 3 diamond, 4 plus */
} SweepConfig;

/* UNDECODED = gray dotted, SC = black, SCL = blue dashed, CA-SCL = red solid.
   Marker shape marks list size. */
static const SweepConfig sweep_configs[] = {
    {DECODER_UNCODED, 1, "UNDECODED", {120, 120, 120}, 3, 4},
    {DECODER_SC,     1, "SC",       {  0,   0,   0}, 0, 0},
    {DECODER_SCL,    2, "SCL-2",    {107, 174, 214}, 8, 1},
    {DECODER_SCL,    4, "SCL-4",    { 49, 130, 189}, 8, 2},
    {DECODER_SCL,    8, "SCL-8",    {  8,  69, 148}, 8, 3},
    {DECODER_CA_SCL, 2, "CA-SCL-2", {252, 141,  89}, 0, 1},
    {DECODER_CA_SCL, 4, "CA-SCL-4", {227,  74,  51}, 0, 2},
    {DECODER_CA_SCL, 8, "CA-SCL-8", {153,   0,  13}, 0, 3}
};
#define SWEEP_CONFIG_COUNT ((int)(sizeof(sweep_configs) / sizeof(sweep_configs[0])))

typedef struct {
    double snr, ber, fer, psnr, ssim;
} SweepPoint; /* stored as points[config * point_count + snr_index] */

typedef enum { METRIC_BER, METRIC_FER, METRIC_PSNR, METRIC_SSIM } Metric;

static double metric_value(const SweepPoint *p, Metric m) {
    switch (m) {
        case METRIC_BER:  return p->ber;
        case METRIC_FER:  return p->fer;
        case METRIC_PSNR: return p->psnr;
        default:          return p->ssim;
    }
}

/* ------------------------------------------------------------------------- */
/* Minimal RGB plotting in pure C (output through libpng)                      */
/* ------------------------------------------------------------------------- */
typedef struct {
    int w, h;
    unsigned char *px;
} RgbCanvas;

typedef struct {
    int x0, x1, y0, y1;            /* plot area in pixels (y0 = top, y1 = bottom) */
    double xmin, xmax, ymin, ymax; /* data range */
    bool logy;
} PlotArea;

typedef struct {
    char ch;
    uint8_t rows[7];
} PlotGlyph;

static const PlotGlyph plot_font[] = {
    {'0', {14,17,19,21,25,17,14}}, {'1', {4,12,4,4,4,4,14}},
    {'2', {14,17,1,2,4,8,31}},     {'3', {31,2,4,2,1,17,14}},
    {'4', {2,6,10,18,31,2,2}},     {'5', {31,16,30,1,1,17,14}},
    {'6', {6,8,16,30,17,17,14}},   {'7', {31,1,2,4,8,8,8}},
    {'8', {14,17,17,14,17,17,14}}, {'9', {14,17,17,15,1,2,12}},
    {'A', {14,17,17,31,17,17,17}},
    {'B', {30,17,17,30,17,17,30}}, {'B', {30,17,17,30,17,17,30}},
    {'C', {14,17,16,16,16,17,14}}, {'D', {30,17,17,17,17,17,30}},
    {'E', {31,16,16,30,16,16,31}}, {'F', {31,16,16,30,16,16,16}},
    {'G', {14,17,16,23,17,17,15}}, {'H', {17,17,17,31,17,17,17}},
    {'I', {14,4,4,4,4,4,14}},      {'J', {7,2,2,2,2,18,12}},
    {'K', {17,18,20,24,20,18,17}}, {'L', {16,16,16,16,16,16,31}},
    {'M', {17,27,21,21,17,17,17}}, {'N', {17,25,25,21,19,19,17}},
    {'O', {14,17,17,17,17,17,14}}, {'P', {30,17,17,30,16,16,16}},
    {'Q', {14,17,17,17,21,18,13}}, {'R', {30,17,17,30,20,18,17}},
    {'S', {15,16,16,14,1,1,30}},   {'T', {31,4,4,4,4,4,4}},
    {'U', {17,17,17,17,17,17,14}}, {'V', {17,17,17,17,17,10,4}},
    {'W', {17,17,17,21,21,27,17}}, {'X', {17,17,10,4,10,17,17}},
    {'Y', {17,17,10,4,4,4,4}},     {'Z', {31,1,2,4,8,16,31}},
    {'.', {0,0,0,0,0,12,12}},      {'-', {0,0,0,31,0,0,0}},
    {'/', {1,1,2,4,8,16,16}},      {'(', {2,4,8,8,8,4,2}},
    {')', {8,4,2,2,2,4,8}},        {'=', {0,0,31,0,31,0,0}},
    {'>', {16,8,4,2,4,8,16}},      {' ', {0,0,0,0,0,0,0}}
};

static uint8_t plot_glyph_row(char ch, int row) {
    size_t count = sizeof(plot_font) / sizeof(plot_font[0]);
    for (size_t i = 0; i < count; ++i) {
        if (plot_font[i].ch == ch) return plot_font[i].rows[row];
    }
    return 0;
}

static bool canvas_create(RgbCanvas *c, int w, int h) {
    c->w = w;
    c->h = h;
    c->px = (unsigned char *)malloc((size_t)w * (size_t)h * 3U);
    if (!c->px) return false;
    memset(c->px, 255, (size_t)w * (size_t)h * 3U);
    return true;
}

static void canvas_free(RgbCanvas *c) {
    free(c->px);
    c->px = NULL;
}

static void canvas_set(RgbCanvas *c, int x, int y, Rgb col) {
    if (x < 0 || y < 0 || x >= c->w || y >= c->h) return;
    unsigned char *p = c->px + ((size_t)y * (size_t)c->w + (size_t)x) * 3U;
    p[0] = col.r;
    p[1] = col.g;
    p[2] = col.b;
}

static void canvas_rect(RgbCanvas *c, int x0, int y0, int x1, int y1, Rgb col) {
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x) canvas_set(c, x, y, col);
}

static void canvas_dot(RgbCanvas *c, int x, int y, int thick, Rgb col) {
    int lo = -(thick / 2);
    int hi = lo + thick - 1;
    for (int dy = lo; dy <= hi; ++dy)
        for (int dx = lo; dx <= hi; ++dx) canvas_set(c, x + dx, y + dy, col);
}

static void canvas_line(RgbCanvas *c, int x0, int y0, int x1, int y1,
                        int thick, int dash, Rgb col) {
    int dx = abs(x1 - x0), sx = (x0 < x1) ? 1 : -1;
    int dy = -abs(y1 - y0), sy = (y0 < y1) ? 1 : -1;
    int err = dx + dy;
    int step = 0;
    for (;;) {
        if (dash <= 0 || (step / dash) % 2 == 0) canvas_dot(c, x0, y0, thick, col);
        if (x0 == x1 && y0 == y1) break;
        int e2 = 2 * err;
        if (e2 >= dy) { err += dy; x0 += sx; }
        if (e2 <= dx) { err += dx; y0 += sy; }
        ++step;
    }
}

static bool marker_inside(int kind, int dx, int dy, int r) {
    switch (kind) {
        case 0:  return dx * dx + dy * dy <= r * r;                 /* circle   */
        case 1:  return abs(dx) <= r && abs(dy) <= r;                /* square   */
        case 2:  return dy >= -r && dy <= r && abs(dx) <= (dy + r) / 2 + 1; /* triangle */
        case 3:  return abs(dx) + abs(dy) <= r + 1;                  /* diamond  */
        default: return (abs(dx) <= 1 && abs(dy) <= r) || (abs(dy) <= 1 && abs(dx) <= r); /* plus */
    }
}

static void canvas_marker(RgbCanvas *c, int cx, int cy, int kind, bool hollow, Rgb col) {
    const int r = 5;
    for (int dy = -r - 1; dy <= r + 1; ++dy) {
        for (int dx = -r - 1; dx <= r + 1; ++dx) {
            if (!marker_inside(kind, dx, dy, r)) continue;
            if (hollow && marker_inside(kind, dx, dy, r - 2)) continue;
            canvas_set(c, cx + dx, cy + dy, col);
        }
    }
}

static int text_width(const char *text, int scale) {
    int n = (int)strlen(text);
    return n ? (n * 6 - 1) * scale : 0;
}

/* Horizontal text starting at the top-left (x, y). */
static void canvas_text(RgbCanvas *c, int x, int y, const char *text, int scale, Rgb col) {
    for (size_t i = 0; text[i] != '\0'; ++i) {
        for (int row = 0; row < 7; ++row) {
            uint8_t bits = plot_glyph_row(text[i], row);
            for (int colbit = 0; colbit < 5; ++colbit) {
                if (!(bits & (uint8_t)(1U << (4 - colbit)))) continue;
                int sx = x + ((int)i * 6 + colbit) * scale;
                int sy = y + row * scale;
                canvas_rect(c, sx, sy, sx + scale - 1, sy + scale - 1, col);
            }
        }
    }
}

/* Text rotated 90 degrees counter-clockwise (reads bottom to top); (x, y) is the
   bottom-left corner of the rotated text. */
static void canvas_text_vertical(RgbCanvas *c, int x, int y, const char *text, int scale, Rgb col) {
    for (size_t i = 0; text[i] != '\0'; ++i) {
        for (int row = 0; row < 7; ++row) {
            uint8_t bits = plot_glyph_row(text[i], row);
            for (int colbit = 0; colbit < 5; ++colbit) {
                if (!(bits & (uint8_t)(1U << (4 - colbit)))) continue;
                int sx = x + row * scale;
                int sy = y - ((int)i * 6 + colbit) * scale;
                canvas_rect(c, sx, sy - scale + 1, sx + scale - 1, sy, col);
            }
        }
    }
}

static bool write_png_rgb(const char *path, const RgbCanvas *c) {
    png_image png;
    memset(&png, 0, sizeof(png));
    png.version = PNG_IMAGE_VERSION;
    png.width = (png_uint_32)c->w;
    png.height = (png_uint_32)c->h;
    png.format = PNG_FORMAT_RGB;
    if (!png_image_write_to_file(&png, path, 0, c->px, 0, NULL)) {
        fprintf(stderr, "Could not write PNG '%s': %s\n", path, png.message);
        png_image_free(&png);
        return false;
    }
    png_image_free(&png);
    return true;
}

static int plot_px(const PlotArea *a, double x) {
    return a->x0 + (int)lround((x - a->xmin) / (a->xmax - a->xmin) * (double)(a->x1 - a->x0));
}

static int plot_py(const PlotArea *a, double v) {
    double t;
    if (a->logy) t = (log10(v) - log10(a->ymin)) / (log10(a->ymax) - log10(a->ymin));
    else t = (v - a->ymin) / (a->ymax - a->ymin);
    return a->y1 - (int)lround(t * (double)(a->y1 - a->y0));
}

/* One metric (all decoders) versus Eb/No -> PNG. */
static bool plot_metric(const char *path, const char *title, const char *ylabel,
                        Metric metric, const SweepPoint *pts, int point_count) {
    const int W = 1000, H = 700;
    const Rgb black = {0, 0, 0}, grid = {222, 222, 222};
    const bool logy = (metric == METRIC_BER || metric == METRIC_FER);
    const int nc = SWEEP_CONFIG_COUNT;
    RgbCanvas cv;
    PlotArea a;
    char label[64];

    if (!canvas_create(&cv, W, H)) return false;
    a.x0 = 120; a.x1 = W - 30; a.y0 = 70; a.y1 = H - 95; a.logy = logy;
    a.xmin = pts[0].snr;
    a.xmax = pts[point_count - 1].snr;
    if (a.xmax <= a.xmin) a.xmax = a.xmin + 1.0;

    /* y range from the data */
    double lo = INFINITY, hi = -INFINITY;
    bool any_zero = false;
    for (int c = 0; c < nc; ++c) {
        for (int s = 0; s < point_count; ++s) {
            double v = metric_value(&pts[c * point_count + s], metric);
            if (logy && v == 0.0) any_zero = true;
            bool usable = logy ? (v > 0.0) : isfinite(v);
            if (!usable) continue;
            if (v < lo) lo = v;
            if (v > hi) hi = v;
        }
    }
    double cap = 0.0;
    if (logy) {
        if (!isfinite(lo)) { lo = 1e-6; hi = 1.0; }
        /* one extra decade at the bottom when some points have no errors at all */
        a.ymin = pow(10.0, floor(log10(lo)) - (any_zero ? 1.0 : 0.0));
        a.ymax = pow(10.0, ceil(log10(hi)));
        if (a.ymax <= a.ymin) a.ymax = a.ymin * 10.0;
    } else if (metric == METRIC_PSNR) {
        if (!isfinite(lo)) { lo = 0.0; hi = 40.0; }
        a.ymin = floor(lo / 10.0) * 10.0;
        a.ymax = ceil(hi / 10.0) * 10.0 + 10.0;
        cap = a.ymax; /* PSNR = infinity (error-free image) is drawn at the top edge */
    } else {
        a.ymin = 0.0;
        a.ymax = 1.0;
    }

    /* grid + tick labels: x */
    double xstep = (a.xmax - a.xmin) <= 4.0 ? 0.5 : 1.0;
    for (double t = ceil(a.xmin / xstep - 1e-9) * xstep; t <= a.xmax + 1e-9; t += xstep) {
        int x = plot_px(&a, t);
        canvas_line(&cv, x, a.y0, x, a.y1, 1, 0, grid);
        canvas_line(&cv, x, a.y1, x, a.y1 + 6, 2, 0, black);
        snprintf(label, sizeof(label), "%.1f", (fabs(t) < 1e-9) ? 0.0 : t); /* avoid "-0.0" */
        canvas_text(&cv, x - text_width(label, 2) / 2, a.y1 + 14, label, 2, black);
    }
    /* grid + tick labels: y */
    if (logy) {
        int e_lo = (int)lround(log10(a.ymin)), e_hi = (int)lround(log10(a.ymax));
        for (int e = e_lo; e <= e_hi; ++e) {
            int y = plot_py(&a, pow(10.0, e));
            canvas_line(&cv, a.x0, y, a.x1, y, 1, 0, grid);
            canvas_line(&cv, a.x0 - 6, y, a.x0, y, 2, 0, black);
            if (e == 0) snprintf(label, sizeof(label), "1");
            else snprintf(label, sizeof(label), "1E%d", e);
            canvas_text(&cv, a.x0 - 12 - text_width(label, 2), y - 7, label, 2, black);
        }
        /* faint minor lines (2..9 x 10^e) */
        for (int e = e_lo; e < e_hi; ++e) {
            for (int k = 2; k <= 9; ++k) {
                int y = plot_py(&a, k * pow(10.0, e));
                canvas_line(&cv, a.x0, y, a.x1, y, 1, 0, (Rgb){240, 240, 240});
            }
        }
    } else {
        double ystep = (metric == METRIC_PSNR) ? 10.0 : 0.2;
        int count = (int)lround((a.ymax - a.ymin) / ystep);
        for (int i = 0; i <= count; ++i) {
            double v = a.ymin + i * ystep;
            int y = plot_py(&a, v);
            canvas_line(&cv, a.x0, y, a.x1, y, 1, 0, grid);
            canvas_line(&cv, a.x0 - 6, y, a.x0, y, 2, 0, black);
            snprintf(label, sizeof(label), (metric == METRIC_PSNR) ? "%.0f" : "%.1f", v);
            canvas_text(&cv, a.x0 - 12 - text_width(label, 2), y - 7, label, 2, black);
        }
    }

    /* curves */
    for (int c = 0; c < nc; ++c) {
        const SweepConfig *cfg = &sweep_configs[c];
        int prev_x = 0, prev_y = 0;
        bool have_prev = false;
        for (int s = 0; s < point_count; ++s) {
            double v = metric_value(&pts[c * point_count + s], metric);
            bool is_inf = false;
            if (metric == METRIC_PSNR && isinf(v) && v > 0) { v = cap; is_inf = true; }
            if (logy && v == 0.0) { v = a.ymin; is_inf = true; } /* no errors observed: drawn on the bottom edge */
            bool usable = logy ? (v > 0.0) : isfinite(v);
            if (!usable) { have_prev = false; continue; } /* error-free points cannot be drawn on a log axis */
            int x = plot_px(&a, pts[c * point_count + s].snr);
            int y = plot_py(&a, v);
            if (have_prev) canvas_line(&cv, prev_x, prev_y, x, y, 2, cfg->dash, cfg->color);
            canvas_marker(&cv, x, y, cfg->marker, is_inf, cfg->color);
            prev_x = x;
            prev_y = y;
            have_prev = true;
        }
    }

    /* frame */
    canvas_line(&cv, a.x0, a.y0, a.x1, a.y0, 2, 0, black);
    canvas_line(&cv, a.x0, a.y1, a.x1, a.y1, 2, 0, black);
    canvas_line(&cv, a.x0, a.y0, a.x0, a.y1, 2, 0, black);
    canvas_line(&cv, a.x1, a.y0, a.x1, a.y1, 2, 0, black);

    /* legend (empty corner: bottom-left for the falling BER/FER curves, top-left for rising PSNR/SSIM) */
    {
        int max_w = 0;
        for (int c = 0; c < nc; ++c) {
            int w = text_width(sweep_configs[c].label, 2);
            if (w > max_w) max_w = w;
        }
        const int row_h = 24, pad = 10, sample_w = 44;
        int box_w = pad * 3 + sample_w + max_w;
        int box_h = pad * 2 + row_h * nc - 6;
        int bx = a.x0 + 16;
        int by = logy ? (a.y1 - box_h - 16) : (a.y0 + 16); /* corner that no curve passes through */
        canvas_rect(&cv, bx, by, bx + box_w, by + box_h, (Rgb){255, 255, 255});
        canvas_line(&cv, bx, by, bx + box_w, by, 1, 0, black);
        canvas_line(&cv, bx, by + box_h, bx + box_w, by + box_h, 1, 0, black);
        canvas_line(&cv, bx, by, bx, by + box_h, 1, 0, black);
        canvas_line(&cv, bx + box_w, by, bx + box_w, by + box_h, 1, 0, black);
        for (int c = 0; c < nc; ++c) {
            const SweepConfig *cfg = &sweep_configs[c];
            int cy = by + pad + c * row_h + 7;
            canvas_line(&cv, bx + pad, cy, bx + pad + sample_w, cy, 2, cfg->dash, cfg->color);
            canvas_marker(&cv, bx + pad + sample_w / 2, cy, cfg->marker, false, cfg->color);
            canvas_text(&cv, bx + pad * 2 + sample_w, cy - 7, cfg->label, 2, black);
        }
    }

    if (metric == METRIC_PSNR) {
        const char *note = "HOLLOW MARKER = ERROR-FREE IMAGE (PSNR = INF)";
        canvas_text(&cv, a.x1 - text_width(note, 1) - 12, a.y1 - 16, note, 1, (Rgb){90, 90, 90});
    } else if (logy) {
        const char *note = "HOLLOW MARKER ON BOTTOM EDGE = NO ERRORS OBSERVED";
        canvas_text(&cv, a.x1 - text_width(note, 1) - 12, a.y0 + 10, note, 1, (Rgb){90, 90, 90});
    }

    /* titles and axis labels */
    canvas_text(&cv, (W - text_width(title, 3)) / 2, 22, title, 3, black);
    canvas_text(&cv, (a.x0 + a.x1 - text_width("EB/NO (DB)", 2)) / 2, H - 34, "EB/NO (DB)", 2, black);
    canvas_text_vertical(&cv, 22, (a.y0 + a.y1 + text_width(ylabel, 2)) / 2, ylabel, 2, black);

    bool ok = write_png_rgb(path, &cv);
    canvas_free(&cv);
    return ok;
}

/* Rows: Eb/No points; columns: original, uncoded, SC, SCL-8, CA-SCL-8 (decoded images saved by the sweep). */
static bool create_sweep_image_grid(const GrayImage *source, const SweepPoint *pts,
                                    int point_count, const char *output_path) {
    static const double targets[] = {0.5, 1.0, 1.5, 2.0};
    static const char *labels[4] = {"UNDECODED", "SC", "SCL-8", "CA-SCL-8"};
    const Rgb black = {0, 0, 0};
    double chosen[4];
    int rows = 0;
    GrayImage decoded[4][4];
    memset(decoded, 0, sizeof(decoded));
    bool ok = false;
    RgbCanvas cv = {0, 0, NULL};

    for (size_t t = 0; t < sizeof(targets) / sizeof(targets[0]); ++t) {
        int best = 0;
        for (int s = 1; s < point_count; ++s) {
            if (fabs(pts[s].snr - targets[t]) < fabs(pts[best].snr - targets[t])) best = s;
        }
        bool dup = false;
        for (int r = 0; r < rows; ++r) if (chosen[r] == pts[best].snr) dup = true;
        if (!dup) chosen[rows++] = pts[best].snr;
    }

    for (int r = 0; r < rows; ++r) {
        for (int c = 0; c < 4; ++c) {
            char path[256];
            snprintf(path, sizeof(path), "%s/sweep_images/%s_snr%.2f.png", g_result_dir, labels[c], chosen[r]);
            if (!read_png_gray(path, &decoded[r][c]) ||
                decoded[r][c].width != source->width || decoded[r][c].height != source->height) {
                fprintf(stderr, "Could not load sweep image: %s\n", path);
                goto cleanup;
            }
        }
    }

    {
        const int pad = 10, left = 56, top = 34;
        const int w = source->width, h = source->height;
        const int scale = (h >= 220) ? 2 : 1;
        if (!canvas_create(&cv, left + 5 * (w + pad) + pad, top + rows * (h + pad) + pad)) goto cleanup;

        const char *heads[5] = {"ORIGINAL", "UNDECODED", "SC", "SCL-8", "CA-SCL-8"};
        for (int c = 0; c < 5; ++c) {
            int x = left + pad + c * (w + pad);
            canvas_text(&cv, x + (w - text_width(heads[c], 2)) / 2, 10, heads[c], 2, black);
        }
        for (int r = 0; r < rows; ++r) {
            int y = top + r * (h + pad);
            char label[64];
            snprintf(label, sizeof(label), "EB/NO=%.2f DB", chosen[r]);
            canvas_text_vertical(&cv, 16, y + (h + text_width(label, scale)) / 2, label, scale, black);
            for (int c = 0; c < 5; ++c) {
                const GrayImage *img = (c == 0) ? source : &decoded[r][c - 1];
                int x = left + pad + c * (w + pad);
                for (int yy = 0; yy < h; ++yy) {
                    for (int xx = 0; xx < w; ++xx) {
                        unsigned char v = img->pixels[(size_t)yy * (size_t)w + (size_t)xx];
                        canvas_set(&cv, x + xx, y + yy, (Rgb){v, v, v});
                    }
                }
            }
        }
        ok = write_png_rgb(output_path, &cv);
    }

cleanup:
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c) free_gray_image(&decoded[r][c]);
    canvas_free(&cv);
    return ok;
}

/* Tables for the report: values at a few Eb/No points + required Eb/No thresholds. */
static void write_summary(FILE *f, const SweepPoint *pts, int point_count) {
    static const double wanted[] = {0.5, 1.0, 1.5, 2.0, 3.0};
    static const char *metric_names[4] = {"BER", "FER", "PSNR (dB)", "SSIM"};
    static const Metric metrics[4] = {METRIC_BER, METRIC_FER, METRIC_PSNR, METRIC_SSIM};
    const int nw = (int)(sizeof(wanted) / sizeof(wanted[0]));
    const int nc = SWEEP_CONFIG_COUNT;
    int idx[8];
    double step = (point_count > 1) ? (pts[1].snr - pts[0].snr) : 1.0;

    for (int w = 0; w < nw; ++w) {
        idx[w] = -1;
        for (int s = 0; s < point_count; ++s) {
            if (fabs(pts[s].snr - wanted[w]) <= step / 2.0 + 1e-9 &&
                (idx[w] < 0 || fabs(pts[s].snr - wanted[w]) < fabs(pts[idx[w]].snr - wanted[w]))) {
                idx[w] = s;
            }
        }
    }

    for (int m = 0; m < 4; ++m) {
        fprintf(f, "### %s\n\n| decoder |", metric_names[m]);
        for (int w = 0; w < nw; ++w) {
            if (idx[w] >= 0) fprintf(f, " Eb/No=%.2f dB |", pts[idx[w]].snr);
        }
        fprintf(f, "\n|---|");
        for (int w = 0; w < nw; ++w) if (idx[w] >= 0) fprintf(f, "---|");
        fprintf(f, "\n");
        for (int c = 0; c < nc; ++c) {
            fprintf(f, "| %s |", sweep_configs[c].label);
            for (int w = 0; w < nw; ++w) {
                if (idx[w] < 0) continue;
                double v = metric_value(&pts[c * point_count + idx[w]], metrics[m]);
                if (metrics[m] == METRIC_BER || metrics[m] == METRIC_FER) fprintf(f, " %.3e |", v);
                else if (metrics[m] == METRIC_PSNR) {
                    if (isinf(v)) fprintf(f, " inf |");
                    else fprintf(f, " %.2f |", v);
                } else fprintf(f, " %.4f |", v);
            }
            fprintf(f, "\n");
        }
        fprintf(f, "\n");
    }

    fprintf(f, "### Lowest Eb/No (dB) in the sweep that reaches the target\n\n"
               "| decoder | PSNR >= 30 dB | PSNR >= 40 dB | error-free image (PSNR = inf) |\n|---|---|---|---|\n");
    for (int c = 0; c < nc; ++c) {
        double t30 = NAN, t40 = NAN, tinf = NAN;
        for (int s = 0; s < point_count; ++s) {
            double p = pts[c * point_count + s].psnr;
            if (isnan(t30) && p >= 30.0) t30 = pts[s].snr;
            if (isnan(t40) && p >= 40.0) t40 = pts[s].snr;
            if (isnan(tinf) && isinf(p)) tinf = pts[s].snr;
        }
        fprintf(f, "| %s |", sweep_configs[c].label);
        double vals[3] = {t30, t40, tinf};
        for (int k = 0; k < 3; ++k) {
            if (isnan(vals[k])) fprintf(f, " not reached |");
            else fprintf(f, " %.2f |", vals[k]);
        }
        fprintf(f, "\n");
    }
    fprintf(f, "\n");
}

/* ------------------------------------------------------------------------- */
/* Eb/No sweep: BER / FER / MAE / MSE / PSNR / SSIM -> CSV, PNG plots           */
/* ------------------------------------------------------------------------- */
static bool run_sweep(const GrayImage *source, double snr_start, double snr_stop,
                      double snr_step, int trials) {
    const int config_count = SWEEP_CONFIG_COUNT;
    char csv_path[4096], image_dir[4096], plot_dir[4096];
    make_result_path(csv_path, sizeof(csv_path), "sweep_results.csv");
    make_result_path(image_dir, sizeof(image_dir), "sweep_images");
    make_result_path(plot_dir, sizeof(plot_dir), "plots");

    size_t pixel_count = (size_t)source->width * (size_t)source->height;
    size_t total_bits = pixel_count * 8U;
    int point_count = (int)floor((snr_stop - snr_start) / snr_step + 1e-9) + 1;

    if (MKDIR(image_dir) != 0 && errno != EEXIST) {
        fprintf(stderr, "Warning: could not create '%s' (errno=%d).\n", image_dir, errno);
    }
    if (MKDIR(plot_dir) != 0 && errno != EEXIST) {
        fprintf(stderr, "Warning: could not create '%s' (errno=%d).\n", plot_dir, errno);
    }
    char original_path[4096];
    make_result_path(original_path, sizeof(original_path), "original_gray.png");
    if (!write_png_gray(original_path, source)) return false;

    SweepPoint *points = (SweepPoint *)calloc((size_t)config_count * (size_t)point_count,
                                              sizeof(SweepPoint));
    if (!points) {
        fprintf(stderr, "Could not allocate sweep result buffer.\n");
        return false;
    }

    FILE *csv = fopen(csv_path, "w");
    if (!csv) {
        fprintf(stderr, "Could not open '%s' for writing.\n", csv_path);
        free(points);
        return false;
    }
    fprintf(csv, "snr_db,decoder,list_size,total_bits,bit_errors,ber,frames,frame_errors,fer,"
                 "mae,mse,psnr_db,ssim,crc_fallback_frames,trials\n");

    g_quiet = true;
    printf("Sweep: Eb/No %.2f..%.2f dB step %.2f (%d points) x %d decoders, %d noise trial(s) per point\n",
           snr_start, snr_stop, snr_step, point_count, config_count, trials);

    for (int s = 0; s < point_count; ++s) {
        double snr_db = snr_start + s * snr_step;
        int info_mask[N];
        /* Same behaviour as the single-run mode: the frozen set is designed at the
           operating Eb/No of each sweep point. */
        construct_frozen_mask(sigma2_from_ebno_db(snr_db), info_mask);

        for (int c = 0; c < config_count; ++c) {
            const SweepConfig *cfg = &sweep_configs[c];
            long bit_errors = 0, crc_fail = 0, frame_errors = 0, frames = 0;
            double mae_sum = 0.0, mse_sum = 0.0, ssim_sum = 0.0;

            for (int t = 0; t < trials; ++t) {
                GrayImage decoded = {0, 0, NULL};
                long be = 0, cp = 0, cf = 0, fe = 0, fr = 0;

                g_trial = t; /* a different noise realization for every trial */
                if (!transmit_decode_image(source, info_mask, cfg->type, cfg->list_size, snr_db,
                                           &decoded, &be, &cp, &cf, &fe, &fr)) {
                    free_gray_image(&decoded);
                    fclose(csv);
                    free(points);
                    g_quiet = false;
                    g_trial = 0;
                    return false;
                }
                ImageStats st = compare_images(source, &decoded);
                bit_errors += be;
                crc_fail += cf;
                frame_errors += fe;
                frames += fr;
                mae_sum += st.mae;
                mse_sum += st.mse;
                ssim_sum += st.ssim;

                /* Keep the trial-0 decoded images for SC and the L=8 decoders (image grid). */
                if (t == 0 && (cfg->list_size == 1 || cfg->list_size == 8)) {
                    char path[8192];
                    snprintf(path, sizeof(path), "%s/%s_snr%.2f.png", image_dir, cfg->label, snr_db);
                    write_png_gray(path, &decoded);
                }
                free_gray_image(&decoded);
            }
            g_trial = 0;

            /* Error counts are summed over all trials; image metrics use the mean MSE
               (PSNR is computed from it) and the mean SSIM. */
            double mae = mae_sum / (double)trials;
            double mse = mse_sum / (double)trials;
            double ssim = ssim_sum / (double)trials;
            double psnr = (mse > 0.0) ? 10.0 * log10((255.0 * 255.0) / mse) : INFINITY;
            size_t bits_all = total_bits * (size_t)trials;
            double ber = (double)bit_errors / (double)bits_all;
            double fer = frames ? (double)frame_errors / (double)frames : 0.0;

            SweepPoint *pt = &points[c * point_count + s];
            pt->snr = snr_db;
            pt->ber = ber;
            pt->fer = fer;
            pt->psnr = psnr;
            pt->ssim = ssim;

            fprintf(csv, "%.4f,%s,%d,%zu,%ld,%.10e,%ld,%ld,%.10e,%.8f,%.8f,%.8f,%.8f,%ld,%d\n",
                    snr_db, cfg->label, cfg->list_size, bits_all, bit_errors, ber,
                    frames, frame_errors, fer, mae, mse, psnr, ssim, crc_fail, trials);
            fflush(csv);

            printf("  Eb/No=%5.2f dB  %-8s BER=%.3e FER=%.3e PSNR=%8.3f dB SSIM=%.4f\n",
                   snr_db, cfg->label, ber, fer, psnr, ssim);
        }
    }

    fclose(csv);
    g_quiet = false;

    /* ---- plots and tables (all produced here in C) ---- */
    bool plots_ok = true;
    char plot_ber[4096], plot_fer[4096], plot_psnr[4096], plot_ssim[4096], plot_grid[4096], summary_path[4096];
    make_result_path(plot_ber, sizeof(plot_ber), "plots/ber.png");
    make_result_path(plot_fer, sizeof(plot_fer), "plots/fer.png");
    make_result_path(plot_psnr, sizeof(plot_psnr), "plots/psnr.png");
    make_result_path(plot_ssim, sizeof(plot_ssim), "plots/ssim.png");
    make_result_path(plot_grid, sizeof(plot_grid), "plots/image_grid.png");
    make_result_path(summary_path, sizeof(summary_path), "summary_table.md");
    plots_ok &= plot_metric(plot_ber,  "BER VS EB/NO",  "BIT ERROR RATE (BER)", METRIC_BER, points, point_count);
    plots_ok &= plot_metric(plot_fer,  "FER VS EB/NO",  "FRAME ERROR RATE (FER)", METRIC_FER, points, point_count);
    plots_ok &= plot_metric(plot_psnr, "PSNR VS EB/NO", "PSNR (DB)", METRIC_PSNR, points, point_count);
    plots_ok &= plot_metric(plot_ssim, "SSIM VS EB/NO", "SSIM", METRIC_SSIM, points, point_count);
    plots_ok &= create_sweep_image_grid(source, points, point_count, plot_grid);

    FILE *summary = fopen(summary_path, "w");
    if (summary) {
        write_summary(summary, points, point_count);
        fclose(summary);
    }
    printf("\n===== Summary =====\n\n");
    write_summary(stdout, points, point_count);

    printf("Sweep finished.\n  CSV    : %s\n  Plots  : %s/ (ber.png, fer.png, psnr.png, ssim.png, image_grid.png)\n"
           "  Table  : %s\n", csv_path, plot_dir, summary_path);
    if (!plots_ok) fprintf(stderr, "Warning: one or more plot files could not be written.\n");
    free(points);
    return true;
}

static void print_usage(const char *program) {
    printf("Usage: %s [input_image] [EbNo_dB] [SCL_list_size] [max_side] [decoder]\n", program);
    printf("decoder: all (default), sc, scl, ca-scl, uncoded\n");
    printf("       %s [input_image] sweep [snr_start snr_stop snr_step [max_side [trials]]]\n", program);
    printf("trials (optional): send the image this many times with different noise and add up the\n");
    printf("                   errors (smoother curves, run time x trials). max_side 0 = keep size.\n");
    printf("max_side (optional): shrink the image so its longer side is at most this many pixels\n");
    printf("                     (e.g. 512). Run time is proportional to the pixel count.\n");
    printf("Example: %s image.png 3.0 8\n", program);
    printf("Example: %s image.png sweep 0 3.25 0.25\n", program);
    printf("Example: %s big_photo.png sweep 0 3.25 0.25 512\n", program);
    printf("Example: %s big_photo.png sweep 0 3.25 0.25 512 5\n", program);
    printf("Input/output use PNG via the C libpng library; Python/Pillow are not required.\n");
    printf("All decoders use the same 504-bit image chunks and the same AWGN sample sequence.\n");
}

int main(int argc, char **argv) {
    const char *input_path = (argc >= 2) ? argv[1] : DEFAULT_INPUT_IMAGE;
    double snr_db = DEFAULT_SNR_DB;
    int list_limit = 8;
    int max_side = 512; /* GUI default keeps image simulations responsive */
    const char *decoder_arg = "all";

    if (argc >= 3 && strcmp(argv[2], "sweep") == 0) {
        double start = 0.0, stop = 3.5, step = 0.25;
        char *end = NULL;
        int trials = 1;
        max_side = 512;
        if (argc != 3 && argc != 6 && argc != 7 && argc != 8) {
            fprintf(stderr, "Sweep needs either no range or: snr_start snr_stop snr_step [max_side [trials]].\n");
            print_usage(argv[0]);
            return 1;
        }
        if (argc >= 6) {
            start = strtod(argv[3], &end);
            if (!end || *end != '\0') { print_usage(argv[0]); return 1; }
            stop = strtod(argv[4], &end);
            if (!end || *end != '\0') { print_usage(argv[0]); return 1; }
            step = strtod(argv[5], &end);
            if (!end || *end != '\0') { print_usage(argv[0]); return 1; }
        }
        if (argc >= 7) {
            long side = strtol(argv[6], &end, 10);
            if (!end || *end != '\0' || side < 0 || (side > 0 && side < 16) || side > 16384) {
                fprintf(stderr, "max_side must be 0 or an integer from 16 to 16384.\n");
                print_usage(argv[0]);
                return 1;
            }
            max_side = (int)side;
        }
        if (argc == 8) {
            long t = strtol(argv[7], &end, 10);
            if (!end || *end != '\0' || t < 1 || t > 1000) {
                fprintf(stderr, "trials must be an integer from 1 to 1000.\n");
                print_usage(argv[0]);
                return 1;
            }
            trials = (int)t;
        }
        if (!isfinite(start) || !isfinite(stop) || !isfinite(step) ||
            step <= 0.0 || stop < start || start < -20.0 || stop > 30.0) {
            fprintf(stderr, "Invalid sweep range (need step>0, start<=stop, within -20..30 dB).\n");
            return 1;
        }
        int points = (int)floor((stop - start) / step + 1e-9) + 1;
        if (points < 1 || points > 201) {
            fprintf(stderr, "Sweep may contain at most 201 SNR points.\n");
            return 1;
        }
        ensure_result_dir();
        GrayImage sweep_source = {0, 0, NULL};
        if (!read_png_gray(input_path, &sweep_source)) {
            fprintf(stderr, "Could not load input image '%s'.\n", input_path);
            return 1;
        }
        printf("Input image: %s (%d x %d, grayscale)\n", input_path,
               sweep_source.width, sweep_source.height);
        if (max_side > 0 && !resize_gray_to_fit(&sweep_source, max_side)) {
            free_gray_image(&sweep_source); return 1;
        }
        printf("N=%d, actual R=%.3f; sweep image size=%d x %d\n", g_n, CODE_RATE,
               sweep_source.width, sweep_source.height);
        bool sweep_ok = run_sweep(&sweep_source, start, stop, step, trials);
        free_gray_image(&sweep_source);
        return sweep_ok ? 0 : 1;
    }

    if (argc >= 3) {
        char *end = NULL;
        snr_db = strtod(argv[2], &end);
        if (!end || *end != '\0' || !isfinite(snr_db) || snr_db < -20.0 || snr_db > 30.0) {
            fprintf(stderr, "Invalid Eb/No value. Use a number between -20 and 30 dB.\n");
            print_usage(argv[0]);
            return 1;
        }
    }
    if (argc >= 4) {
        char *end = NULL;
        long value = strtol(argv[3], &end, 10);
        if (!end || *end != '\0' || value < 2 || value > MAX_LIST_SIZE) {
            fprintf(stderr, "SCL list size must be an integer from 2 to %d.\n", MAX_LIST_SIZE);
            print_usage(argv[0]);
            return 1;
        }
        list_limit = (int)value;
    }
    if (argc >= 5) {
        char *end = NULL;
        long side = strtol(argv[4], &end, 10);
        if (!end || *end != '\0' || side < 0 || (side > 0 && side < 16) || side > 16384) {
            fprintf(stderr, "max_side must be 0 (keep original) or 16..16384.\n");
            print_usage(argv[0]);
            return 1;
        }
        max_side = (int)side;
    }
    if (argc >= 6) decoder_arg = argv[5];
    if (argc >= 7) {
        char *end = NULL; long parsed_n = strtol(argv[6], &end, 10);
        if (!end || *end != '\0' || parsed_n < 64 || parsed_n > 1024) { fprintf(stderr, "N must be a power of two from 64 to 1024.\n"); return 1; }
        int new_k = 0, new_depth = 0; double target_r = 0.5;
        if (argc >= 8) { target_r = strtod(argv[7], &end); if (!end || *end != '\0') { fprintf(stderr, "Invalid R.\n"); return 1; } }
        if (!valid_code_parameters((int)parsed_n, target_r, &new_k, &new_depth)) { fprintf(stderr, "Use N=64,128,256,512,1024 and R in 0.15..0.90; rounded K must exceed CRC length 8.\n"); return 1; }
        g_n = (int)parsed_n; g_k = new_k; g_depth = new_depth;
    }
    if (argc >= 9) {
        if (strlen(argv[8]) >= sizeof(g_result_dir)) { fprintf(stderr, "Output path is too long.\n"); return 1; }
        strcpy(g_result_dir, argv[8]);
    }
    if (argc > 9) { print_usage(argv[0]); return 1; }

    DecoderType selected = DECODER_SC;
    bool run_all = false;
    if (strcmp(decoder_arg, "all") == 0) run_all = true;
    else if (strcmp(decoder_arg, "sc") == 0) selected = DECODER_SC;
    else if (strcmp(decoder_arg, "scl") == 0) selected = DECODER_SCL;
    else if (strcmp(decoder_arg, "ca-scl") == 0) selected = DECODER_CA_SCL;
    else if (strcmp(decoder_arg, "uncoded") == 0) selected = DECODER_UNCODED;
    else {
        fprintf(stderr, "Unknown decoder '%s'. Use all, sc, scl, ca-scl or uncoded.\n", decoder_arg);
        return 1;
    }

    seed_rng();
    ensure_result_dir();
    GrayImage source = {0, 0, NULL};
    if (!read_png_gray(input_path, &source)) {
        fprintf(stderr, "Could not load input image '%s'. PNG images only.\n", input_path);
        return 1;
    }
    if (max_side > 0 && !resize_gray_to_fit(&source, max_side)) {
        free_gray_image(&source); return 1;
    }
    printf("Input image: %s (%d x %d, grayscale)\n", input_path, source.width, source.height);
    char original_out[4096], uncoded_out_buf[4096], sc_out_buf[4096], scl_out_buf[4096], ca_out_buf[4096], comparison_out[4096];
    make_result_path(original_out, sizeof(original_out), "original_gray.png");
    make_result_path(uncoded_out_buf, sizeof(uncoded_out_buf), "decoded_uncoded.png");
    make_result_path(sc_out_buf, sizeof(sc_out_buf), "decoded_sc.png");
    make_result_path(scl_out_buf, sizeof(scl_out_buf), "decoded_scl.png");
    make_result_path(ca_out_buf, sizeof(ca_out_buf), "decoded_ca_scl.png");
    make_result_path(comparison_out, sizeof(comparison_out), "comparison.png");
    write_png_gray(original_out, &source);
    printf("Channel: BPSK + AWGN, Eb/No=%.2f dB; common noise enabled.\n", snr_db);
    printf("N=%d, actual R=%.5f (K=%d); SC/SCL payload up to %d bits; CA-SCL payload %d + %d CRC bits.\n",
           g_n, CODE_RATE, g_k, g_k, CA_PAYLOAD_BITS, CRC_BITS);
    printf("SCL list size: %d\n", list_limit);

    int info_mask[N];
    construct_frozen_mask(sigma2_from_ebno_db(snr_db), info_mask);
    const char *uncoded_out = uncoded_out_buf;
    const char *sc_out = sc_out_buf;
    const char *scl_out = scl_out_buf;
    const char *ca_out = ca_out_buf;

    bool uncoded_ok = false, sc_ok = false, scl_ok = false, ca_ok = false;
    if (run_all || selected == DECODER_UNCODED)
        uncoded_ok = save_decoder_output(&source, input_path, DECODER_UNCODED, list_limit,
                                         info_mask, snr_db, uncoded_out);
    if (run_all || selected == DECODER_SC)
        sc_ok = save_decoder_output(&source, input_path, DECODER_SC, list_limit,
                                    info_mask, snr_db, sc_out);
    if (run_all || selected == DECODER_SCL)
        scl_ok = save_decoder_output(&source, input_path, DECODER_SCL, list_limit,
                                     info_mask, snr_db, scl_out);
    if (run_all || selected == DECODER_CA_SCL)
        ca_ok = save_decoder_output(&source, input_path, DECODER_CA_SCL, list_limit,
                                    info_mask, snr_db, ca_out);

    bool success = run_all ? (uncoded_ok && sc_ok && scl_ok && ca_ok)
                           : (selected == DECODER_UNCODED ? uncoded_ok :
                              selected == DECODER_SC ? sc_ok :
                              selected == DECODER_SCL ? scl_ok : ca_ok);
    if (run_all && success) {
        bool comparison_ok = create_comparison_image(original_out, uncoded_out, sc_out, scl_out, ca_out, comparison_out);
        if (comparison_ok) printf("Comparison image: %s\n", comparison_out);
        else fprintf(stderr, "Could not create comparison image.\n");
    }
    if (success && !run_all) {
        const char *output_path = selected == DECODER_UNCODED ? uncoded_out :
                                  selected == DECODER_SC ? sc_out :
                                  selected == DECODER_SCL ? scl_out : ca_out;
        printf("Selected decoder output: %s\n", output_path);
    }
    free_gray_image(&source);
    if (!success) {
        fprintf(stderr, "One or more requested decoder outputs could not be created.\n");
        return 1;
    }
    printf("Image simulation completed.\n");
    return 0;
}