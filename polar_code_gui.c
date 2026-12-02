#define _CRT_SECURE_NO_WARNINGS
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <commdlg.h>
#include <shellapi.h>
#include <commctrl.h>
#include <shlobj.h>
#include <objbase.h>
#include <png.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <stdbool.h>

/* The image simulation engine is compiled into this GUI executable. */
int polar_image_entry(int argc, char **argv);

#define APP_TITLE "Polar Code - 이미지 전송 시뮬레이터"
#define WM_APP_RUN_FINISHED (WM_APP + 17)
#define TIMER_LOG 1

enum {
    ID_IMAGE_PATH = 100,
    ID_BROWSE,
    ID_N,
    ID_R,
    ID_EBNO,
    ID_LIST,
    ID_RESULT_PATH,
    ID_BROWSE_RESULT,
    ID_CHECK_SC,
    ID_CHECK_CA_SCL,
    ID_CHECK_SCL,
    ID_CHECK_UNCODED,
    ID_RUN,
    ID_OPEN_FOLDER,
    ID_LOG,
    ID_STATUS,
    ID_CHART,
    ID_NOTE
};

enum {
    DECODER_SC       = 1u << 0,
    DECODER_CA_SCL   = 1u << 1,
    DECODER_SCL      = 1u << 2,
    DECODER_UNCODED  = 1u << 3
};

typedef struct {
    char image[MAX_PATH];
    unsigned int decoder_mask;
    double ebno;
    int list_size;
    int n;
    double r;
} RunConfig;

typedef struct {
    int width;
    int height;
    unsigned char *bgra;
} PreviewImage;

static HINSTANCE g_instance;
static HWND g_main;
static HWND g_image_path, g_browse, g_n, g_r;
static HWND g_check_sc, g_check_ca_scl, g_check_scl, g_check_uncoded;
static HWND g_ebno, g_list, g_result_path, g_browse_result;
static HWND g_label_image, g_label_decoder, g_label_ebno, g_label_list, g_label_result;
static HWND g_run, g_open_folder, g_log, g_status, g_chart, g_note;
static HFONT g_font;
static char g_app_dir[MAX_PATH];
static char g_result_dir[MAX_PATH];
static char g_log_path[MAX_PATH];
static char g_preview_path[MAX_PATH];
static char g_last_output_path[MAX_PATH];
static RunConfig g_request;
static HANDLE g_worker_thread;
static volatile LONG g_running = 0;
static volatile LONG g_worker_done = 0;
static volatile LONG g_worker_code = 0;
static long long g_log_position = 0;

static void reset_live_view(void);
static void update_list_size_control(BOOL controls_enabled);

static void path_join(char *out, size_t out_size, const char *dir, const char *name) {
    snprintf(out, out_size, "%s\\%s", dir, name);
}

static void get_control_text(HWND h, char *out, size_t n) {
    if (!n) return;
    GetWindowTextA(h, out, (int)n);
    out[n - 1] = '\0';
}

static HWND make_control(const char *klass, const char *text, DWORD style,
                         int x, int y, int w, int h, int id, HWND parent) {
    HWND ctrl = CreateWindowExA(0, klass, text, WS_CHILD | WS_VISIBLE | style,
                                x, y, w, h, parent, (HMENU)(INT_PTR)id,
                                g_instance, NULL);
    if (ctrl && g_font) SendMessageA(ctrl, WM_SETFONT, (WPARAM)g_font, TRUE);
    return ctrl;
}

static HWND make_label(const char *text, int x, int y, int w, int h) {
    return make_control("STATIC", text, SS_LEFT, x, y, w, h, 0, g_main);
}

static HWND make_edit(const char *text, int x, int y, int w, int h, int id, BOOL readonly) {
    DWORD style = WS_BORDER | ES_AUTOHSCROLL;
    if (readonly) style |= ES_READONLY;
    HWND hEdit = make_control("EDIT", text, style, x, y, w, h, id, g_main);
    return hEdit;
}

static void set_status(const char *text) {
    if (g_status) SetWindowTextA(g_status, text);
}

static BOOL is_checked(HWND control) {
    return control && SendMessageA(control, BM_GETCHECK, 0, 0) == BST_CHECKED;
}

static BOOL list_size_is_required(void) {
    return is_checked(g_check_ca_scl) || is_checked(g_check_scl);
}

static unsigned int selected_decoder_mask(void) {
    unsigned int mask = 0;
    if (is_checked(g_check_sc))      mask |= DECODER_SC;
    if (is_checked(g_check_ca_scl))  mask |= DECODER_CA_SCL;
    if (is_checked(g_check_scl))     mask |= DECODER_SCL;
    if (is_checked(g_check_uncoded)) mask |= DECODER_UNCODED;
    return mask;
}

static void update_list_size_control(BOOL controls_enabled) {
    BOOL enable_list = controls_enabled && list_size_is_required();
    if (g_label_list) EnableWindow(g_label_list, enable_list);
    if (g_list) EnableWindow(g_list, enable_list);
}

static void set_input_controls_enabled(BOOL enabled) {
    HWND controls[] = {
        g_image_path, g_browse, g_n, g_r,
        g_check_sc, g_check_ca_scl, g_check_scl, g_check_uncoded,
        g_ebno, g_result_path, g_browse_result
    };
    for (size_t i = 0; i < sizeof(controls) / sizeof(controls[0]); ++i) {
        if (controls[i]) EnableWindow(controls[i], enabled);
    }
    update_list_size_control(enabled);
}

static void append_log(const char *text, size_t len) {
    if (!g_log || !text || !len) return;
    int end = GetWindowTextLengthA(g_log);
    SendMessageA(g_log, EM_SETSEL, (WPARAM)end, (LPARAM)end);
    /* The log is ASCII-dominant; byte-preserving appending also keeps GCC output readable. */
    char *copy = (char *)malloc(len + 1);
    if (!copy) return;
    memcpy(copy, text, len);
    copy[len] = '\0';
    SendMessageA(g_log, EM_REPLACESEL, FALSE, (LPARAM)copy);
    free(copy);
    SendMessageA(g_log, EM_SCROLLCARET, 0, 0);
}

static void poll_log_file(void) {
    HANDLE h = CreateFileA(g_log_path, GENERIC_READ,
                           FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
                           NULL, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, NULL);
    if (h == INVALID_HANDLE_VALUE) return;
    LARGE_INTEGER file_size, pos;
    if (!GetFileSizeEx(h, &file_size) || file_size.QuadPart < g_log_position) {
        g_log_position = 0;
    }
    pos.QuadPart = g_log_position;
    if (!SetFilePointerEx(h, pos, NULL, FILE_BEGIN)) { CloseHandle(h); return; }
    char buf[8192];
    DWORD got = 0;
    while (ReadFile(h, buf, (DWORD)(sizeof(buf) - 1), &got, NULL) && got > 0) {
        append_log(buf, got);
        g_log_position += got;
        if (got < sizeof(buf) - 1) break;
    }
    CloseHandle(h);
}

static bool parse_double_edit(HWND h, double *v) {
    char text[128], *end = NULL;
    get_control_text(h, text, sizeof(text));
    *v = strtod(text, &end);
    return end && end != text && *end == '\0' && isfinite(*v);
}

static bool parse_long_edit(HWND h, long *v) {
    char text[128], *end = NULL;
    get_control_text(h, text, sizeof(text));
    *v = strtol(text, &end, 10);
    return end && end != text && *end == '\0';
}

static bool sync_result_directory(bool show_error) {
    char path[MAX_PATH];
    get_control_text(g_result_path, path, sizeof(path));
    if (path[0] == '\0') {
        if (show_error) MessageBoxA(g_main, "결과 저장 폴더를 지정해 주세요.", APP_TITLE, MB_ICONWARNING);
        return false;
    }
    DWORD attr = GetFileAttributesA(path);
    if (attr == INVALID_FILE_ATTRIBUTES) {
        if (!CreateDirectoryA(path, NULL)) {
            if (show_error) MessageBoxA(g_main, "결과 폴더를 만들 수 없습니다. 경로를 확인해 주세요.", APP_TITLE, MB_ICONERROR);
            return false;
        }
        attr = GetFileAttributesA(path);
    }
    if (attr == INVALID_FILE_ATTRIBUTES || !(attr & FILE_ATTRIBUTE_DIRECTORY)) {
        if (show_error) MessageBoxA(g_main, "저장 경로는 파일이 아니라 폴더여야 합니다.", APP_TITLE, MB_ICONWARNING);
        return false;
    }
    size_t path_len = strlen(path);
    while (path_len > 3 && (path[path_len - 1] == '\\' || path[path_len - 1] == '/')) path[--path_len] = '\0';
    strncpy(g_result_dir, path, sizeof(g_result_dir) - 1);
    g_result_dir[sizeof(g_result_dir) - 1] = '\0';
    path_join(g_log_path, sizeof(g_log_path), g_result_dir, "gui_run.log");
    return true;
}

static void result_path_for_decoder(const char *decoder, char *out, size_t out_size) {
    const char *leaf = "decoded_sc.png";
    if (strcmp(decoder, "all") == 0) leaf = "comparison.png";
    else if (strcmp(decoder, "ca-scl") == 0) leaf = "decoded_ca_scl.png";
    else if (strcmp(decoder, "scl") == 0) leaf = "decoded_scl.png";
    else if (strcmp(decoder, "uncoded") == 0) leaf = "decoded_uncoded.png";
    path_join(out, out_size, g_result_dir, leaf);
}

static bool make_request_from_controls(void) {
    ZeroMemory(&g_request, sizeof(g_request));

    g_request.decoder_mask = selected_decoder_mask();
    if (g_request.decoder_mask == 0) {
        MessageBoxA(g_main, "실행할 Decoding Alg를 하나 이상 선택해 주세요.", APP_TITLE, MB_ICONWARNING);
        return false;
    }

    long n = 0;
    double r = 0.0;
    if (!parse_long_edit(g_n, &n) || n < 64 || n > 1024 || (n & (n - 1)) != 0) {
        MessageBoxA(g_main, "N은 64, 128, 256, 512, 1024 중 하나여야 합니다.", APP_TITLE, MB_ICONWARNING);
        return false;
    }
    if (!parse_double_edit(g_r, &r) || r < 0.15 || r > 0.90) {
        MessageBoxA(g_main, "R은 0.15 이상 0.90 이하로 입력해 주세요.", APP_TITLE, MB_ICONWARNING);
        return false;
    }
    long k = (long)lround((double)n * r);
    if (k <= 8 || k > n) {
        MessageBoxA(g_main, "선택한 N과 R에서 K=round(N×R)가 CRC 8비트보다 커야 합니다.", APP_TITLE, MB_ICONWARNING);
        return false;
    }
    g_request.n = (int)n;
    g_request.r = r;

    get_control_text(g_image_path, g_request.image, sizeof(g_request.image));
    if (!g_request.image[0]) {
        MessageBoxA(g_main, "먼저 PNG 이미지를 선택해 주세요.", APP_TITLE, MB_ICONWARNING);
        return false;
    }

    if (!parse_double_edit(g_ebno, &g_request.ebno) ||
        g_request.ebno < -20.0 || g_request.ebno > 30.0) {
        MessageBoxA(g_main, "Eb/N0는 -20~30 dB 범위의 숫자로 입력해 주세요.", APP_TITLE, MB_ICONWARNING);
        return false;
    }

    /* List Size is relevant only to SCL and CA-SCL. */
    if (g_request.decoder_mask & (DECODER_SCL | DECODER_CA_SCL)) {
        int li = (int)SendMessageA(g_list, CB_GETCURSEL, 0, 0);
        const int list_sizes[4] = {2, 4, 8, 16};
        if (li < 0 || li > 3) {
            MessageBoxA(g_main, "List Size를 선택해 주세요.", APP_TITLE, MB_ICONWARNING);
            return false;
        }
        g_request.list_size = list_sizes[li];
    } else {
        /* The image engine still receives a valid list-size argument for SC/Uncoded. */
        g_request.list_size = 8;
    }

    if (!sync_result_directory(true)) return false;

    snprintf(g_preview_path, sizeof(g_preview_path), "%s", g_request.image);

    /* Keep the combined comparison preview when all four algorithms are selected. */
    g_last_output_path[0] = '\0';
    const unsigned int all_decoders = DECODER_SC | DECODER_CA_SCL | DECODER_SCL | DECODER_UNCODED;
    if (g_request.decoder_mask == all_decoders) {
        result_path_for_decoder("all", g_last_output_path, sizeof(g_last_output_path));
    } else if (g_request.decoder_mask & DECODER_UNCODED) {
        result_path_for_decoder("uncoded", g_last_output_path, sizeof(g_last_output_path));
    } else if (g_request.decoder_mask & DECODER_SCL) {
        result_path_for_decoder("scl", g_last_output_path, sizeof(g_last_output_path));
    } else if (g_request.decoder_mask & DECODER_CA_SCL) {
        result_path_for_decoder("ca-scl", g_last_output_path, sizeof(g_last_output_path));
    } else {
        result_path_for_decoder("sc", g_last_output_path, sizeof(g_last_output_path));
    }

    return true;
}

static int run_one_decoder(const char *decoder, const char *display_name) {
    char snr[48], list[24], side[24], n[24], r[24];
    snprintf(snr, sizeof(snr), "%.6f", g_request.ebno);
    snprintf(list, sizeof(list), "%d", g_request.list_size);
    snprintf(side, sizeof(side), "0"); /* original image dimensions */
    snprintf(n, sizeof(n), "%d", g_request.n);
    snprintf(r, sizeof(r), "%.8f", g_request.r);

    char *args[9];
    args[0] = (char *)"polar_image_engine";
    args[1] = g_request.image;
    args[2] = snr;
    args[3] = list;
    args[4] = side;
    args[5] = (char *)decoder;
    args[6] = n;
    args[7] = r;
    args[8] = g_result_dir;

    fprintf(stdout,
            "\n============================================================\n"
            "Decoding Alg: %s\nN=%d, requested R=%.4f, Eb/N0=%.3f dB\n"
            "List Size (SCL/CA-SCL): %d\nOutput directory: %s\n"
            "============================================================\n",
            display_name, g_request.n, g_request.r, g_request.ebno,
            g_request.list_size, g_result_dir);
    fflush(stdout);
    return polar_image_entry(9, args);
}

static DWORD WINAPI simulation_worker(LPVOID unused) {
    (void)unused;
    CreateDirectoryA(g_result_dir, NULL);
    FILE *logf = freopen(g_log_path, "w", stdout);
    if (logf) {
        setvbuf(stdout, NULL, _IONBF, 0);
        (void)freopen(g_log_path, "a", stderr);
        setvbuf(stderr, NULL, _IONBF, 0);
    }

    fprintf(stdout, "Polar Code: image simulation\nN=%d, requested R=%.4f\n",
            g_request.n, g_request.r);

    struct DecoderJob {
        unsigned int bit;
        const char *argument;
        const char *display_name;
    } jobs[] = {
        { DECODER_SC,      "sc",      "SC" },
        { DECODER_CA_SCL,  "ca-scl",  "CA-SCL" },
        { DECODER_SCL,     "scl",     "SCL" },
        { DECODER_UNCODED, "uncoded", "Uncoded" }
    };

    int final_rc = 0;
    const unsigned int all_decoders = DECODER_SC | DECODER_CA_SCL | DECODER_SCL | DECODER_UNCODED;

    /* Preserve the engine's original ALL behavior and comparison.png output. */
    if (g_request.decoder_mask == all_decoders) {
        final_rc = run_one_decoder("all", "All (SC, CA-SCL, SCL, Uncoded)");
    } else {
        BOOL already_ran_one = FALSE;
        for (size_t i = 0; i < sizeof(jobs) / sizeof(jobs[0]); ++i) {
            if (!(g_request.decoder_mask & jobs[i].bit)) continue;

            /* Reset the live progress files between selected algorithms. */
            if (already_ran_one) {
                char stale[MAX_PATH * 2];
                path_join(stale, sizeof(stale), g_result_dir, "live_frame.png");
                DeleteFileA(stale);
                path_join(stale, sizeof(stale), g_result_dir, "live_info.txt");
                DeleteFileA(stale);
            }

            int rc = run_one_decoder(jobs[i].argument, jobs[i].display_name);
            if (rc != 0 && final_rc == 0) final_rc = rc;
            already_ran_one = TRUE;
        }
    }

    fprintf(stdout, "\n선택한 이미지 시뮬레이션 작업이 모두 종료되었습니다.\n");
    fflush(stdout);
    fflush(stderr);
    InterlockedExchange(&g_worker_code, final_rc);
    InterlockedExchange(&g_running, 0);
    InterlockedExchange(&g_worker_done, 1);
    PostMessageA(g_main, WM_APP_RUN_FINISHED, (WPARAM)final_rc, 0);
    return 0;
}

static void start_simulation(void) {
    if (InterlockedCompareExchange(&g_running, 1, 0) != 0) return;
    if (!make_request_from_controls()) {
        InterlockedExchange(&g_running, 0);
        return;
    }
    InterlockedExchange(&g_worker_done, 0);
    InterlockedExchange(&g_worker_code, 0);
    g_log_position = 0;
    reset_live_view();
    {
        char stale[MAX_PATH * 2];
        const char *leaf[] = {"live_frame.png", "live_info.txt", "original_gray.png"};
        for (int i = 0; i < 3; ++i) {
            path_join(stale, sizeof(stale), g_result_dir, leaf[i]);
            DeleteFileA(stale);
        }
    }
    SetWindowTextA(g_log, "");
    EnableWindow(g_run, FALSE);
    set_input_controls_enabled(FALSE);
    set_status("시뮬레이션 실행 중입니다.");
    InvalidateRect(g_chart, NULL, TRUE);

    DWORD thread_id = 0;
    g_worker_thread = CreateThread(NULL, 0, simulation_worker, NULL, 0, &thread_id);
    if (!g_worker_thread) {
        InterlockedExchange(&g_running, 0);
        EnableWindow(g_run, TRUE);
        set_input_controls_enabled(TRUE);
        set_status("시뮬레이션을 시작하지 못했습니다.");
        MessageBoxA(g_main, "시뮬레이션 실행 스레드를 만들지 못했습니다.", APP_TITLE, MB_ICONERROR);
        return;
    }
}

static bool read_png_for_preview(const char *path, PreviewImage *out) {
    if (!path || !path[0]) return false;
    png_image png;
    memset(&png, 0, sizeof(png));
    png.version = PNG_IMAGE_VERSION;
    if (!png_image_begin_read_from_file(&png, path)) {
        png_image_free(&png);
        return false;
    }
    if (png.width == 0 || png.height == 0 || png.width > 12000 || png.height > 12000) {
        png_image_free(&png);
        return false;
    }
    png.format = PNG_FORMAT_BGRA;
    png_alloc_size_t bytes = PNG_IMAGE_SIZE(png);
    unsigned char *pixels = (unsigned char *)malloc((size_t)bytes);
    if (!pixels) { png_image_free(&png); return false; }
    if (!png_image_finish_read(&png, NULL, pixels, 0, NULL)) {
        free(pixels); png_image_free(&png); return false;
    }
    out->width = (int)png.width;
    out->height = (int)png.height;
    out->bgra = pixels;
    png_image_free(&png);
    return true;
}

static void blit_image(HDC hdc, const PreviewImage *image, RECT rc) {
    int avail_w = rc.right - rc.left;
    int avail_h = rc.bottom - rc.top;
    if (avail_w < 8 || avail_h < 8 || image->width <= 0 || image->height <= 0) return;
    double scale_x = (double)avail_w / image->width;
    double scale_y = (double)avail_h / image->height;
    double scale = scale_x < scale_y ? scale_x : scale_y;
    if (scale > 4.0) scale = 4.0;
    int dw = (int)(image->width * scale);
    int dh = (int)(image->height * scale);
    int dx = rc.left + (avail_w - dw) / 2;
    int dy = rc.top + (avail_h - dh) / 2;

    BITMAPINFO bmi;
    ZeroMemory(&bmi, sizeof(bmi));
    bmi.bmiHeader.biSize = sizeof(BITMAPINFOHEADER);
    bmi.bmiHeader.biWidth = image->width;
    bmi.bmiHeader.biHeight = -image->height;
    bmi.bmiHeader.biPlanes = 1;
    bmi.bmiHeader.biBitCount = 32;
    bmi.bmiHeader.biCompression = BI_RGB;
    SetStretchBltMode(hdc, COLORONCOLOR); /* keep pixels sharp when enlarged */
    StretchDIBits(hdc, dx, dy, dw, dh, 0, 0, image->width, image->height,
                  image->bgra, &bmi, DIB_RGB_COLORS, SRCCOPY);
}

static void draw_preview(HDC hdc, RECT rc) {
    SetBkMode(hdc, TRANSPARENT);
    if (!g_preview_path[0]) {
        DrawTextA(hdc, "PNG 이미지 미리보기", -1, &rc,
                  DT_CENTER | DT_VCENTER | DT_WORDBREAK);
        return;
    }
    PreviewImage image = {0, 0, NULL};
    if (!read_png_for_preview(g_preview_path, &image)) {
        DrawTextA(hdc, "미리보기 표시 불가능", -1,
                  &rc, DT_CENTER | DT_VCENTER | DT_WORDBREAK);
        return;
    }
    rc.left += 10; rc.right -= 10; rc.top += 10; rc.bottom -= 10;
    blit_image(hdc, &image, rc);
    free(image.bgra);
}

/* ---- live decoding view: original (left) | picture recovered so far (right) ---- */
static PreviewImage g_live_original = {0, 0, NULL};
static char g_live_original_src[MAX_PATH];

static void reset_live_view(void) {
    if (g_live_original.bgra) free(g_live_original.bgra);
    g_live_original.bgra = NULL;
    g_live_original.width = g_live_original.height = 0;
    g_live_original_src[0] = '\0';
}

static bool read_live_info(char *name, size_t name_size, long long *done, long long *total, long *errors) {
    char path[MAX_PATH * 2];
    path_join(path, sizeof(path), g_result_dir, "live_info.txt");
    FILE *fp = fopen(path, "r");
    if (!fp) return false;
    char nm[64] = "";
    long long d = 0, t = 0; long e = 0;
    int got = fscanf(fp, "%63s %lld %lld %ld", nm, &d, &t, &e);
    fclose(fp);
    if (got != 4 || t <= 0) return false;
    snprintf(name, name_size, "%s", nm);
    *done = d; *total = t; *errors = e;
    return true;
}

static void draw_live(HDC hdc, RECT rc) {
    SetBkMode(hdc, TRANSPARENT);
    SetTextColor(hdc, RGB(40, 48, 60));

    /* original: the engine writes original_gray.png (resized, gray); before that use the input file */
    char orig_path[MAX_PATH * 2];
    path_join(orig_path, sizeof(orig_path), g_result_dir, "original_gray.png");
    const char *want = orig_path;
    FILE *probe = fopen(orig_path, "rb");
    if (probe) fclose(probe); else want = g_request.image;
    if (strcmp(want, g_live_original_src) != 0) {
        reset_live_view();
        if (read_png_for_preview(want, &g_live_original)) {
            snprintf(g_live_original_src, sizeof(g_live_original_src), "%s", want);
        }
    }

    char live_path[MAX_PATH * 2];
    path_join(live_path, sizeof(live_path), g_result_dir, "live_frame.png");
    PreviewImage live = {0, 0, NULL};
    bool have_live = read_png_for_preview(live_path, &live);

    char name[64] = "";
    long long done = 0, total = 0; long errors = 0;
    bool have_info = read_live_info(name, sizeof(name), &done, &total, &errors);

    int w = rc.right - rc.left, h = rc.bottom - rc.top;
    int title_h = 26, bar_h = 54;
    RECT left_img  = {rc.left + 8,           rc.top + title_h, rc.left + w / 2 - 6, rc.bottom - bar_h};
    RECT right_img = {rc.left + w / 2 + 6,   rc.top + title_h, rc.right - 8,        rc.bottom - bar_h};

    RECT t1 = {left_img.left, rc.top + 2, left_img.right, rc.top + title_h};
    RECT t2 = {right_img.left, rc.top + 2, right_img.right, rc.top + title_h};
    DrawTextA(hdc, "원본", -1, &t1, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
    char title[128];
    snprintf(title, sizeof(title), have_info ? "%s 복원 중..." : "복원 대기 중...", name);
    DrawTextA(hdc, title, -1, &t2, DT_CENTER | DT_VCENTER | DT_SINGLELINE);

    if (g_live_original.bgra) blit_image(hdc, &g_live_original, left_img);
    if (have_live) blit_image(hdc, &live, right_img);
    if (live.bgra) free(live.bgra);

    /* progress bar + numbers */
    double frac = (have_info && total > 0) ? (double)done / (double)total : 0.0;
    if (frac < 0.0) frac = 0.0;
    if (frac > 1.0) frac = 1.0;
    RECT bar = {rc.left + 12, rc.bottom - bar_h + 8, rc.right - 12, rc.bottom - bar_h + 24};
    HBRUSH back = CreateSolidBrush(RGB(225, 229, 235));
    FillRect(hdc, &bar, back); DeleteObject(back);
    RECT fill = bar;
    fill.right = bar.left + (LONG)((bar.right - bar.left) * frac);
    HBRUSH fg = CreateSolidBrush(RGB(60, 120, 200));
    FillRect(hdc, &fill, fg); DeleteObject(fg);

    char info[256];
    if (have_info) {
        double ber = (done > 0) ? (double)errors / ((double)done * 8.0) : 0.0;
        snprintf(info, sizeof(info), "%s: %lld / %lld 픽셀 복원 (%.0f%%)   지금까지 비트 오류 %ld (BER %.3e)",
                 name, done, total, frac * 100.0, errors, ber);
    } else {
        snprintf(info, sizeof(info), "시뮬레이션 시작 중...");
    }
    RECT ir = {rc.left + 12, rc.bottom - bar_h + 28, rc.right - 12, rc.bottom - 4};
    DrawTextA(hdc, info, -1, &ir, DT_LEFT | DT_TOP | DT_SINGLELINE | DT_END_ELLIPSIS);
    (void)h;
}

static void browse_image(void) {
    char path[MAX_PATH] = "";
    OPENFILENAMEA ofn;
    ZeroMemory(&ofn, sizeof(ofn));
    ofn.lStructSize = sizeof(ofn);
    ofn.hwndOwner = g_main;
    ofn.lpstrFilter = "PNG 이미지 (*.png)\0*.png\0모든 파일 (*.*)\0*.*\0\0";
    ofn.lpstrFile = path;
    ofn.nMaxFile = MAX_PATH;
    ofn.Flags = OFN_FILEMUSTEXIST | OFN_PATHMUSTEXIST | OFN_HIDEREADONLY;
    ofn.lpstrTitle = "입력 PNG 이미지 선택";
    if (GetOpenFileNameA(&ofn)) {
        SetWindowTextA(g_image_path, path);
        strncpy(g_preview_path, path, sizeof(g_preview_path) - 1);
        InvalidateRect(g_chart, NULL, TRUE);
    }
}

static void browse_result_folder(void) {
    BROWSEINFOA bi;
    ZeroMemory(&bi, sizeof(bi));
    bi.hwndOwner = g_main;
    bi.lpszTitle = "시뮬레이션 결과를 저장할 폴더를 선택하세요.";
    bi.ulFlags = BIF_RETURNONLYFSDIRS | BIF_NEWDIALOGSTYLE;
    LPITEMIDLIST pidl = SHBrowseForFolderA(&bi);
    if (!pidl) return;
    char path[MAX_PATH] = "";
    BOOL ok = SHGetPathFromIDListA(pidl, path);
    CoTaskMemFree(pidl);
    if (ok && path[0]) {
        SetWindowTextA(g_result_path, path);
        (void)sync_result_directory(false);
    }
}

static void open_result_folder(void) {
    if (!sync_result_directory(true)) return;
    CreateDirectoryA(g_result_dir, NULL);
    HINSTANCE result = ShellExecuteA(g_main, "open", g_result_dir, NULL, g_app_dir, SW_SHOWNORMAL);
    if ((INT_PTR)result <= 32)
        MessageBoxA(g_main, "결과 폴더를 열지 못했습니다. 저장 경로를 확인해 주세요.", APP_TITLE, MB_ICONERROR);
}

static void paint_chart(HWND hwnd, HDC hdc) {
    HGDIOBJ old_font = GetCurrentObject(hdc, OBJ_FONT);
    if (g_font) SelectObject(hdc, g_font);

    RECT rc;
    GetClientRect(hwnd, &rc);
    HBRUSH bg = CreateSolidBrush(RGB(250, 251, 253));
    FillRect(hdc, &rc, bg);
    DeleteObject(bg);

    HPEN border = CreatePen(PS_SOLID, 1, RGB(220, 225, 232));
    HGDIOBJ old_pen = SelectObject(hdc, border);
    HGDIOBJ old_brush = SelectObject(hdc, GetStockObject(HOLLOW_BRUSH));
    Rectangle(hdc, rc.left, rc.top, rc.right, rc.bottom);
    SelectObject(hdc, old_pen);
    SelectObject(hdc, old_brush);
    DeleteObject(border);

    RECT inner = rc;
    inner.left += 12;
    inner.right -= 12;
    inner.top += 12;
    inner.bottom -= 12;

    if (InterlockedCompareExchange(&g_running, 0, 0) != 0)
        draw_live(hdc, inner);
    else
        draw_preview(hdc, inner);

    if (old_font) SelectObject(hdc, old_font);
}


static void create_controls(HWND hwnd) {
    g_main = hwnd;

    /* =====================================================
       1. Header
       ===================================================== */
    make_label("POLAR CODE", 24, 12, 180, 30);

    /* =====================================================
       2. Simulation settings group
       ===================================================== */
    make_control("BUTTON", "시뮬레이션 파라미터 설정", BS_GROUPBOX,
                 18, 44, 1222, 190, 0, hwnd);

    /* 2-1. Polar Code parameters: N and R
       N, R are placed on the right side of the first row. */
    make_label("N", 38, 67, 22, 24);
    g_n = make_edit("1024", 74, 63, 80, 30, ID_N, FALSE);

    make_label("R", 178, 67, 22, 24);
    g_r = make_edit("0.5", 204, 63, 80, 30, ID_R, FALSE);

    make_label("(N: 64~1024, 2의 거듭제곱 / R: 0.15~0.90)",
            300, 67, 480, 24);


    /* 2-2. Input image */
    g_label_image = make_label("입력 이미지 (PNG)", 38, 105, 125, 24);

    g_image_path = make_edit("", 165, 101, 900, 30,
                             ID_IMAGE_PATH, FALSE);

    g_browse = make_control("BUTTON", "찾아보기...", BS_PUSHBUTTON,
                            1080, 101, 120, 30, ID_BROWSE, hwnd);


    /* 2-3. Decoding algorithm checkboxes */
    g_label_decoder = make_label("Decoding Alg", 38, 145, 105, 24);

    g_check_sc = make_control("BUTTON", "SC",
                              BS_AUTOCHECKBOX | WS_TABSTOP,
                              150, 141, 55, 28, ID_CHECK_SC, hwnd);

    g_check_ca_scl = make_control("BUTTON", "CA-SCL",
                                  BS_AUTOCHECKBOX | WS_TABSTOP,
                                  210, 141, 82, 28, ID_CHECK_CA_SCL, hwnd);

    g_check_scl = make_control("BUTTON", "SCL",
                               BS_AUTOCHECKBOX | WS_TABSTOP,
                               298, 141, 60, 28, ID_CHECK_SCL, hwnd);

    g_check_uncoded = make_control("BUTTON", "Uncoded",
                                   BS_AUTOCHECKBOX | WS_TABSTOP,
                                   364, 141, 92, 28,
                                   ID_CHECK_UNCODED, hwnd);

    /* Default: all four algorithms are selected. */
    SendMessageA(g_check_sc, BM_SETCHECK, BST_CHECKED, 0);
    SendMessageA(g_check_ca_scl, BM_SETCHECK, BST_CHECKED, 0);
    SendMessageA(g_check_scl, BM_SETCHECK, BST_CHECKED, 0);
    SendMessageA(g_check_uncoded, BM_SETCHECK, BST_CHECKED, 0);


    /* Eb/N0 */
    g_label_ebno = make_label("Eb/N0 (dB)", 490, 145, 85, 24);

    g_ebno = make_edit("1.0", 580, 141, 80, 30,
                       ID_EBNO, FALSE);


    /* List Size */
    g_label_list = make_label("List Size", 690, 145, 75, 24);

    g_list = make_control("COMBOBOX", "",
                          CBS_DROPDOWNLIST | WS_VSCROLL,
                          770, 141, 88, 150, ID_LIST, hwnd);

    SendMessageA(g_list, CB_ADDSTRING, 0, (LPARAM)"2");
    SendMessageA(g_list, CB_ADDSTRING, 0, (LPARAM)"4");
    SendMessageA(g_list, CB_ADDSTRING, 0, (LPARAM)"8");
    SendMessageA(g_list, CB_ADDSTRING, 0, (LPARAM)"16");

    SendMessageA(g_list, CB_SETCURSEL, 2, 0);


    /* 2-4. Result directory */
    g_label_result = make_label("결과 저장 위치", 38, 185, 125, 24);

    g_result_path = make_edit(g_result_dir, 165, 181, 915, 30,
                              ID_RESULT_PATH, FALSE);

    g_browse_result = make_control("BUTTON", "폴더 선택...",
                                   BS_PUSHBUTTON,
                                   1090, 181, 110, 30,
                                   ID_BROWSE_RESULT, hwnd);


    /* =====================================================
       3. Separator
       ===================================================== */
    make_control("STATIC", "", SS_ETCHEDHORZ,
                 18, 242, 1202, 2, 0, hwnd);


    /* =====================================================
       4. Simulation controls
       ===================================================== */
    g_run = make_control("BUTTON", "이미지 시뮬레이션 실행",
                         BS_DEFPUSHBUTTON,
                         18, 254, 225, 36, ID_RUN, hwnd);

    g_open_folder = make_control("BUTTON", "결과 폴더 열기",
                                 BS_PUSHBUTTON,
                                 253, 254, 170, 36,
                                 ID_OPEN_FOLDER, hwnd);

    g_status = make_control("STATIC", "준비",
                            SS_LEFT,
                            450, 260, 770, 24,
                            ID_STATUS, hwnd);


    /* Description */
    g_note = make_control("STATIC",
        "선택한 Decoding Alg를 순서대로 실행합니다. 실행 중에는 원본 이미지와 복원 진행 화면이 오른쪽에 표시됩니다.",
        SS_LEFT,
        18, 298, 1210, 25,
        ID_NOTE, hwnd);


    /* =====================================================
       5. Result display area
       ===================================================== */

    /* Execution log */
    make_label("실행 로그", 18, 327, 100, 22);

    g_log = make_control("EDIT", "",
        ES_MULTILINE | ES_AUTOVSCROLL |
        ES_READONLY | WS_VSCROLL |
        WS_HSCROLL | WS_BORDER,
        18, 352, 485, 383,
        ID_LOG, hwnd);

    SendMessageA(g_log, EM_SETLIMITTEXT, 2000000, 0);


    /* Image preview and live decoding progress */
    make_label("이미지 복원 과정", 520, 327, 200, 22);

    g_chart = CreateWindowExA(
        WS_EX_CLIENTEDGE,
        "POLAR_CHART",
        "",
        WS_CHILD | WS_VISIBLE,
        520, 352, 740, 383,
        hwnd,
        (HMENU)(INT_PTR)ID_CHART,
        g_instance,
        NULL
    );

    if (g_chart && g_font) {
        SendMessageA(g_chart, WM_SETFONT, (WPARAM)g_font, TRUE);
    }


    /* =====================================================
       6. Initial control state
       ===================================================== */
    update_list_size_control(TRUE);
}


static LRESULT CALLBACK chart_proc(HWND hwnd, UINT msg, WPARAM wp, LPARAM lp) {
    switch (msg) {
        case WM_PAINT: {
            PAINTSTRUCT ps;
            HDC hdc = BeginPaint(hwnd, &ps);
            RECT crc;
            GetClientRect(hwnd, &crc);
            HDC mem = CreateCompatibleDC(hdc);
            HBITMAP bmp = CreateCompatibleBitmap(hdc, crc.right, crc.bottom);
            HGDIOBJ old_bmp = SelectObject(mem, bmp);
            paint_chart(hwnd, mem);
            BitBlt(hdc, 0, 0, crc.right, crc.bottom, mem, 0, 0, SRCCOPY);
            SelectObject(mem, old_bmp);
            DeleteObject(bmp);
            DeleteDC(mem);
            EndPaint(hwnd, &ps);
            return 0;
        }
        case WM_ERASEBKGND:
            return 1;
    }
    return DefWindowProcA(hwnd, msg, wp, lp);
}

static LRESULT CALLBACK main_proc(HWND hwnd, UINT msg, WPARAM wp, LPARAM lp) {
    switch (msg) {
        case WM_CREATE:
            create_controls(hwnd);
            SetTimer(hwnd, TIMER_LOG, 150, NULL);
            return 0;

        case WM_COMMAND:
            switch (LOWORD(wp)) {
                case ID_BROWSE:
                    browse_image();
                    return 0;
                case ID_RUN:
                    start_simulation();
                    return 0;
                case ID_OPEN_FOLDER:
                    open_result_folder();
                    return 0;
                case ID_BROWSE_RESULT:
                    browse_result_folder();
                    return 0;
                case ID_CHECK_SC:
                case ID_CHECK_CA_SCL:
                case ID_CHECK_SCL:
                case ID_CHECK_UNCODED:
                    if (HIWORD(wp) == BN_CLICKED)
                        update_list_size_control(TRUE);
                    return 0;
            }
            break;

        case WM_TIMER:
            if (wp == TIMER_LOG) {
                poll_log_file();
                if (InterlockedCompareExchange(&g_running, 0, 0) != 0)
                    InvalidateRect(g_chart, NULL, FALSE);
            }
            return 0;

        case WM_APP_RUN_FINISHED: {
            poll_log_file();
            EnableWindow(g_run, TRUE);
            set_input_controls_enabled(TRUE);
            int rc = (int)wp;
            if (rc == 0) {
                set_status("이미지 시뮬레이션이 정상적으로 완료되었습니다.");
                if (g_last_output_path[0])
                    snprintf(g_preview_path, sizeof(g_preview_path), "%s", g_last_output_path);
            } else {
                char status[180];
                snprintf(status, sizeof(status),
                         "시뮬레이션이 오류 코드 %d로 종료되었습니다. 실행 로그를 확인하세요.", rc);
                set_status(status);
                snprintf(g_preview_path, sizeof(g_preview_path), "%s", g_request.image);
            }
            InvalidateRect(g_chart, NULL, TRUE);
            if (g_worker_thread) {
                CloseHandle(g_worker_thread);
                g_worker_thread = NULL;
            }
            return 0;
        }

        case WM_CLOSE:
            if (InterlockedCompareExchange(&g_running, 0, 0) != 0) {
                int answer = MessageBoxA(hwnd,
                    "시뮬레이션이 아직 실행 중입니다. 창을 닫으면 시뮬레이션이 중단됩니다. 그래도 닫을까요?",
                    APP_TITLE, MB_ICONWARNING | MB_YESNO);
                if (answer != IDYES) return 0;
            }
            DestroyWindow(hwnd);
            return 0;

        case WM_DESTROY:
            KillTimer(hwnd, TIMER_LOG);
            if (g_worker_thread) CloseHandle(g_worker_thread);
            PostQuitMessage(0);
            return 0;
    }
    return DefWindowProcA(hwnd, msg, wp, lp);
}

int WINAPI WinMain(HINSTANCE instance, HINSTANCE prev, LPSTR cmd, int show) {
    (void)prev;
    (void)cmd;

    HRESULT com_hr = CoInitializeEx(NULL, COINIT_APARTMENTTHREADED);
    BOOL com_initialized = SUCCEEDED(com_hr);
    g_instance = instance;

    char exe_path[MAX_PATH];
    DWORD length = GetModuleFileNameA(NULL, exe_path, MAX_PATH);
    if (length == 0 || length >= MAX_PATH) strcpy(exe_path, ".\\PolarCode.exe");
    char *last_slash = strrchr(exe_path, '\\');
    if (last_slash) *last_slash = '\0';
    else strcpy(exe_path, ".");

    snprintf(g_app_dir, sizeof(g_app_dir), "%s", exe_path);
    SetCurrentDirectoryA(g_app_dir);
    path_join(g_result_dir, sizeof(g_result_dir), g_app_dir, "result");
    path_join(g_log_path, sizeof(g_log_path), g_result_dir, "gui_run.log");
    CreateDirectoryA(g_result_dir, NULL);

    g_font = CreateFontA(18, 0, 0, 0, FW_NORMAL, FALSE, FALSE, FALSE,
                         DEFAULT_CHARSET, OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS,
                         CLEARTYPE_QUALITY, DEFAULT_PITCH | FF_DONTCARE, "Malgun Gothic");

    INITCOMMONCONTROLSEX icc = { sizeof(icc), ICC_STANDARD_CLASSES };
    InitCommonControlsEx(&icc);

    WNDCLASSEXA chart_wc;
    ZeroMemory(&chart_wc, sizeof(chart_wc));
    chart_wc.cbSize = sizeof(chart_wc);
    chart_wc.lpfnWndProc = chart_proc;
    chart_wc.hInstance = instance;
    chart_wc.lpszClassName = "POLAR_CHART";
    chart_wc.hCursor = LoadCursor(NULL, IDC_ARROW);
    chart_wc.hbrBackground = (HBRUSH)(COLOR_WINDOW + 1);
    RegisterClassExA(&chart_wc);

    WNDCLASSEXA wc;
    ZeroMemory(&wc, sizeof(wc));
    wc.cbSize = sizeof(wc);
    wc.lpfnWndProc = main_proc;
    wc.hInstance = instance;
    wc.lpszClassName = "POLAR_CODE_MAIN";
    wc.hCursor = LoadCursor(NULL, IDC_ARROW);
    wc.hIcon = LoadIcon(NULL, IDI_APPLICATION);
    wc.hbrBackground = (HBRUSH)(COLOR_BTNFACE + 1);
    RegisterClassExA(&wc);

    HWND hwnd = CreateWindowExA(0, wc.lpszClassName, APP_TITLE,
        WS_OVERLAPPED | WS_CAPTION | WS_SYSMENU | WS_MINIMIZEBOX,
        CW_USEDEFAULT, CW_USEDEFAULT, 1280, 800,
        NULL, NULL, instance, NULL);
    if (!hwnd) {
        if (com_initialized) CoUninitialize();
        return 1;
    }

    ShowWindow(hwnd, show);
    UpdateWindow(hwnd);

    MSG msg;
    while (GetMessageA(&msg, NULL, 0, 0) > 0) {
        TranslateMessage(&msg);
        DispatchMessageA(&msg);
    }

    if (g_live_original.bgra) free(g_live_original.bgra);
    if (g_font) DeleteObject(g_font);
    if (com_initialized) CoUninitialize();
    return (int)msg.wParam;
}
