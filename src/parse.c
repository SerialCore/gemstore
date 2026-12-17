/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <gemstore/parse.h>
#include <gemstore/input.h>
#include <gemstore/types.h>
#include <gemstore/model/cscale.h>

#include "cJSON.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <math.h>

static char *read_input_file(const char *filename)
{
    FILE *f = fopen(filename, "rb");
    char *buffer;
    long size;

    if (!f) {
        fprintf(stderr, "Cannot open %s\n", filename);
        exit(1);
    }

    if (fseek(f, 0, SEEK_END) != 0) {
        fclose(f);
        fprintf(stderr, "Cannot seek %s\n", filename);
        exit(1);
    }

    size = ftell(f);
    if (size < 0) {
        fclose(f);
        fprintf(stderr, "Cannot determine size of %s\n", filename);
        exit(1);
    }

    if (fseek(f, 0, SEEK_SET) != 0) {
        fclose(f);
        fprintf(stderr, "Cannot rewind %s\n", filename);
        exit(1);
    }

    buffer = (char *)malloc((size_t)size + 1);
    if (!buffer) {
        fclose(f);
        fprintf(stderr, "Out of memory while reading %s\n", filename);
        exit(1);
    }

    if (fread(buffer, 1, (size_t)size, f) != (size_t)size) {
        free(buffer);
        fclose(f);
        fprintf(stderr, "Cannot read %s\n", filename);
        exit(1);
    }

    buffer[size] = '\0';
    fclose(f);
    return buffer;
}

static cJSON *read_object_item(const cJSON *object, const char *key)
{
    cJSON *item = cJSON_GetObjectItemCaseSensitive(object, key);
    if (!cJSON_IsObject(item)) {
        fprintf(stderr, "Missing or invalid object: %s\n", key);
        exit(1);
    }
    return item;
}

static cJSON *read_string_item(const cJSON *object, const char *key)
{
    cJSON *item = cJSON_GetObjectItemCaseSensitive(object, key);
    if (!cJSON_IsString(item) || item->valuestring == NULL) {
        fprintf(stderr, "Missing or invalid string: %s\n", key);
        exit(1);
    }
    return item;
}

static cJSON *read_number_item(const cJSON *object, const char *key)
{
    cJSON *item = cJSON_GetObjectItemCaseSensitive(object, key);
    if (!cJSON_IsNumber(item)) {
        fprintf(stderr, "Missing or invalid number: %s\n", key);
        exit(1);
    }
    return item;
}

static cJSON *read_array_item(const cJSON *object, const char *key)
{
    cJSON *item = cJSON_GetObjectItemCaseSensitive(object, key);
    if (!cJSON_IsArray(item)) {
        fprintf(stderr, "Missing or invalid array: %s\n", key);
        exit(1);
    }
    return item;
}

static double read_number_or(const cJSON *object, const char *key, double fallback)
{
    cJSON *item = cJSON_GetObjectItemCaseSensitive(object, key);

    if (item == NULL) return fallback;
    if (!cJSON_IsNumber(item)) {
        fprintf(stderr, "Invalid number: %s\n", key);
        exit(1);
    }
    return item->valuedouble;
}

static obe_leg_type_t parse_obe_leg_name(const char *name)
{
    if (strcmp(name, "DIRAC") == 0) return OBE_LEG_DIRAC;
    if (strcmp(name, "VECTOR") == 0) return OBE_LEG_VECTOR;
    if (strcmp(name, "PSEUDOSCALAR") == 0) return OBE_LEG_PSEUDOSCALAR;
    if (strcmp(name, "SPIN32") == 0) return OBE_LEG_SPIN32;
    fprintf(stderr, "Unknown OBE leg type: %s\n", name);
    exit(1);
}

static void parse_task_section(const cJSON *root, argsInput_t *input)
{
    const char *task = read_string_item(root, "task")->valuestring;

    if (strcmp(task, "SPECTRA") == 0) input->task = TASK_SPECTRA;
    else if (strcmp(task, "FITTING") == 0) input->task = TASK_FITTING;
    else if (strcmp(task, "SCATTER") == 0) input->task = TASK_SCATTER;
    else if (strcmp(task, "3P0DECAY") == 0) input->task = TASK_3P0DECAY;
    else {
        fprintf(stderr, "Unknown task: %s\n", task);
        exit(1);
    }
}

static void parse_model_section(const cJSON *root, argsInput_t *input);
static void parse_model_hybrid(const cJSON *model_json, argsInput_t *input)
{
    static const char *pair_key[MOL3_PAIR_N] = { "model1", "model2", "model3" };
    int p;

    input->model = MODEL_HYBRID;
    for (p = 0; p < MOL3_PAIR_N; p++) {
        cJSON *wrap = cJSON_CreateObject();
        cJSON *src = read_object_item(model_json, pair_key[p]);

        if (wrap == NULL) {
            fprintf(stderr, "Out of memory while parsing %s\n", pair_key[p]);
            exit(1);
        }
        cJSON_AddItemReferenceToObject(wrap, "model", src);
        parse_model_section(wrap, input);
        input->mol3_pairs[p].model = input->model;
        input->mol3_pairs[p].param = input->param;
        strncpy(input->mol3_pairs[p].param_file, input->param_file, 256);
        input->mol3_pairs[p].param_file[255] = '\0';
        cJSON_Delete(wrap);
    }
    input->model = MODEL_HYBRID;
}

static void parse_model_section(const cJSON *root, argsInput_t *input)
{
    cJSON *model_json = read_object_item(root, "model");
    const char *type = read_string_item(model_json, "type")->valuestring;
    const char *param;

    if (strcmp(type, "HYBRID") == 0) {
        parse_model_hybrid(model_json, input);
        return;
    }

    if (strcmp(type, "GISTRING") == 0) input->model = MODEL_GISTRING;
    else if (strcmp(type, "GISCREEN") == 0) input->model = MODEL_GISCREEN;
    else if (strcmp(type, "NRSTRING") == 0) input->model = MODEL_NRSTRING;
    else if (strcmp(type, "NRSCREEN") == 0) input->model = MODEL_NRSCREEN;
    else if (strcmp(type, "BAGMIT") == 0) input->model = MODEL_BAGMIT;
    else if (strcmp(type, "QMCSTAD") == 0) input->model = MODEL_QMCSTAD;
    else if (strcmp(type, "QMCMOD") == 0) input->model = MODEL_QMCMOD;
    else if (strcmp(type, "OBESTAT") == 0) input->model = MODEL_OBESTAT;
    else if (strcmp(type, "YUKAWA") == 0) input->model = MODEL_YUKAWA;
    else if (strcmp(type, "EFTCONT") == 0) input->model = MODEL_EFTCONT;
    else if (strcmp(type, "HALQCD") == 0) input->model = MODEL_HALQCD;
    else if (strcmp(type, "QPC3P0") == 0) input->model = MODEL_QPC3P0;
    else {
        fprintf(stderr, "Unknown model type: %s\n", type);
        exit(1);
    }

    param = read_string_item(model_json, "param")->valuestring;

    if (input->model == MODEL_GISTRING) {
        if (strcmp(param, "GISTRING_MESON") == 0) input->param = PARAM_GISTRING_MESON;
        else if (strcmp(param, "GISTRING_BARYON") == 0) input->param = PARAM_GISTRING_BARYON;
        else if (strcmp(param, "GISTRING_CUSTOM") == 0) input->param = PARAM_GISTRING_CUSTOM;
        else {
            fprintf(stderr, "Unknown GISTRING parameter set: %s\n", param);
            exit(1);
        }
    }
    else if (input->model == MODEL_GISCREEN) {
        if (strcmp(param, "GISCREEN_MESON") == 0) input->param = PARAM_GISCREEN_MESON;
        else if (strcmp(param, "GISCREEN_BBBAR") == 0) input->param = PARAM_GISCREEN_BBBAR;
        else if (strcmp(param, "GISCREEN_BCBAR") == 0) input->param = PARAM_GISCREEN_BCBAR;
        else if (strcmp(param, "GISCREEN_BSBAR") == 0) input->param = PARAM_GISCREEN_BSBAR;
        else if (strcmp(param, "GISCREEN_CCBAR") == 0) input->param = PARAM_GISCREEN_CCBAR;
        else if (strcmp(param, "GISCREEN_CSBAR") == 0) input->param = PARAM_GISCREEN_CSBAR;
        else if (strcmp(param, "GISCREEN_CUSTOM") == 0) input->param = PARAM_GISCREEN_CUSTOM;
        else {
            fprintf(stderr, "Unknown GISCREEN parameter set: %s\n", param);
            exit(1);
        }
    }
    else if (input->model == MODEL_NRSTRING) {
        if (strcmp(param, "NRSTRING_MESON") == 0) input->param = PARAM_NRSTRING_MESON;
        else if (strcmp(param, "NRSTRING_CUSTOM") == 0) input->param = PARAM_NRSTRING_CUSTOM;
        else {
            fprintf(stderr, "Unknown NRSTRING parameter set: %s\n", param);
            exit(1);
        }
    }
    else if (input->model == MODEL_NRSCREEN) {
        if (strcmp(param, "NRSCREEN_MESON") == 0) input->param = PARAM_NRSCREEN_MESON;
        else if (strcmp(param, "NRSCREEN_CUSTOM") == 0) input->param = PARAM_NRSCREEN_CUSTOM;
        else {
            fprintf(stderr, "Unknown NRSCREEN parameter set: %s\n", param);
            exit(1);
        }
    }
    else if (input->model == MODEL_BAGMIT) {
        if (strcmp(param, "BAGMIT_DEFAULT") == 0) input->param = PARAM_BAGMIT_DEFAULT;
        else if (strcmp(param, "BAGMIT_CUSTOM") == 0) input->param = PARAM_BAGMIT_CUSTOM;
        else {
            fprintf(stderr, "Unknown BAGMIT parameter set: %s\n", param);
            exit(1);
        }
    }
    else if (input->model == MODEL_QMCSTAD) {
        if (strcmp(param, "QMCSTAD_DEFAULT") == 0) input->param = PARAM_QMCSTAD_DEFAULT;
        else if (strcmp(param, "QMCSTAD_CUSTOM") == 0) input->param = PARAM_QMCSTAD_CUSTOM;
        else {
            fprintf(stderr, "Unknown QMCSTAD parameter set: %s\n", param);
            exit(1);
        }
    }
    else if (input->model == MODEL_QMCMOD) {
        if (strcmp(param, "QMCMOD_CUSTOM") == 0) input->param = PARAM_QMCMOD_CUSTOM;
        else {
            fprintf(stderr, "Unknown QMCMOD parameter set: %s\n", param);
            exit(1);
        }
    }
    else if (input->model == MODEL_OBESTAT) {
        if (strcmp(param, "OBESTAT_CUSTOM") == 0) input->param = PARAM_OBESTAT_CUSTOM;
        else {
            fprintf(stderr, "Unknown OBESTAT parameter set: %s\n", param);
            exit(1);
        }
    }
    else if (input->model == MODEL_YUKAWA) {
        if (strcmp(param, "YUKAWA_MT13") == 0) input->param = PARAM_YUKAWA_MT13;
        else if (strcmp(param, "YUKAWA_CUSTOM") == 0) input->param = PARAM_YUKAWA_CUSTOM;
        else {
            fprintf(stderr, "Unknown YUKAWA parameter set: %s\n", param);
            exit(1);
        }
    }
    else if (input->model == MODEL_EFTCONT) {
        if (strcmp(param, "EFTCONT_CUSTOM") == 0) input->param = PARAM_EFTCONT_CUSTOM;
        else {
            fprintf(stderr, "Unknown EFTCONT parameter set: %s\n", param);
            exit(1);
        }
    }
    else if (input->model == MODEL_HALQCD) {
        if (strcmp(param, "HALQCD_CUSTOM") == 0) input->param = PARAM_HALQCD_CUSTOM;
        else {
            fprintf(stderr, "Unknown HALQCD parameter set: %s\n", param);
            exit(1);
        }
    }
    else if (input->model == MODEL_QPC3P0) {
        if (strcmp(param, "QPC3P0_CUSTOM") == 0) input->param = PARAM_QPC3P0_CUSTOM;
        else {
            fprintf(stderr, "Unknown QPC3P0 parameter set: %s\n", param);
            exit(1);
        }
    }

    if (input->param == PARAM_GISTRING_CUSTOM || input->param == PARAM_GISCREEN_CUSTOM
        || input->param == PARAM_NRSTRING_CUSTOM || input->param == PARAM_NRSCREEN_CUSTOM
        || input->param == PARAM_BAGMIT_CUSTOM || input->param == PARAM_QMCSTAD_CUSTOM
        || input->param == PARAM_QMCMOD_CUSTOM || input->param == PARAM_OBESTAT_CUSTOM
        || input->param == PARAM_YUKAWA_CUSTOM || input->param == PARAM_EFTCONT_CUSTOM
        || input->param == PARAM_HALQCD_CUSTOM || input->param == PARAM_QPC3P0_CUSTOM) {
        const char *file = read_string_item(model_json, "file")->valuestring;
        if (strlen(file) > 0) {
            strncpy(input->param_file, file, 256);
            input->param_file[255] = '\0';
        }
        else {
            fprintf(stderr, "Missing parameter file for custom parameter set\n");
            exit(1);
        }
    }
}

static void parse_qpc_system(const cJSON *system_json, argsInput_t *input)
{
    cJSON *initial = read_object_item(system_json, "initial");
    cJSON *final_json = read_array_item(system_json, "final");
    int n = cJSON_GetArraySize(final_json);
    int i;

    if (n != QPC_FINAL_N) {
        fprintf(stderr, "3P0DECAY final must contain two mesons\n");
        exit(1);
    }
    input->qpc_initial.f1 = read_number_item(initial, "f1")->valueint;
    input->qpc_initial.f2 = read_number_item(initial, "f2")->valueint;
    input->qpc_initial.n = read_number_item(initial, "n")->valueint;
    input->qpc_initial.S = read_number_item(initial, "S")->valuedouble;
    input->qpc_initial.L = read_number_item(initial, "L")->valuedouble;
    input->qpc_initial.J = read_number_item(initial, "J")->valuedouble;
    input->qpc_initial.mass = read_number_item(initial, "mass")->valuedouble;
    input->qpc_initial.beta = read_number_item(initial, "beta")->valuedouble;
    for (i = 0; i < QPC_FINAL_N; i++) {
        cJSON *item = cJSON_GetArrayItem(final_json, i);
        if (!cJSON_IsObject(item)) {
            fprintf(stderr, "final meson %d is not an object\n", i + 1);
            exit(1);
        }
        input->qpc_final[i].f1 = read_number_item(item, "f1")->valueint;
        input->qpc_final[i].f2 = read_number_item(item, "f2")->valueint;
        input->qpc_final[i].n = read_number_item(item, "n")->valueint;
        input->qpc_final[i].S = read_number_item(item, "S")->valuedouble;
        input->qpc_final[i].L = read_number_item(item, "L")->valuedouble;
        input->qpc_final[i].J = read_number_item(item, "J")->valuedouble;
        input->qpc_final[i].mass = read_number_item(item, "mass")->valuedouble;
        input->qpc_final[i].beta = read_number_item(item, "beta")->valuedouble;
    }
    input->qpc_F = read_number_item(system_json, "F")->valuedouble;
    input->qpc_fl1 = read_number_item(system_json, "fl1")->valuedouble;
    input->qpc_fl2 = read_number_item(system_json, "fl2")->valuedouble;
}

static void parse_system_section(const cJSON *root, argsInput_t *input)
{
    cJSON *system_json = read_object_item(root, "system");
    const char *type = read_string_item(system_json, "type")->valuestring;

    if (strcmp(type, "BAG") == 0) input->system = SYSTEM_BAG;
    else if (strcmp(type, "MESON") == 0) input->system = SYSTEM_MESON;
    else if (strcmp(type, "BARYON") == 0) input->system = SYSTEM_BARYON;
    else if (strcmp(type, "MOLECUL2") == 0) input->system = SYSTEM_MOLECUL2;
    else if (strcmp(type, "MOLECUL3") == 0) input->system = SYSTEM_MOLECUL3;
    else {
        fprintf(stderr, "Unsupported system type: %s\n", type);
        exit(1);
    }

    if (input->system == SYSTEM_BAG) {
        input->nn = read_number_item(system_json, "nn")->valueint;
        input->ns = read_number_item(system_json, "ns")->valueint;
        input->nc = read_number_item(system_json, "nc")->valueint;
        input->nb = read_number_item(system_json, "nb")->valueint;
        input->f1 = (int)read_number_or(system_json, "f1", 0.0);
        input->f2 = (int)read_number_or(system_json, "f2", 0.0);
        input->f3 = (int)read_number_or(system_json, "f3", 0.0);
        input->f4 = (int)read_number_or(system_json, "f4", 0.0);
        input->f5 = (int)read_number_or(system_json, "f5", 0.0);
        input->f6 = (int)read_number_or(system_json, "f6", 0.0);
        if (input->model == MODEL_QMCSTAD || input->model == MODEL_QMCMOD) {
            input->rho_b = read_number_item(system_json, "rho_b")->valuedouble;
            input->temp = read_number_item(system_json, "temp")->valuedouble;
            if (input->rho_b < 0.0 || input->temp < 0.0) {
                fprintf(stderr, "QMC rho_b and temp must be non-negative\n");
                exit(1);
            }
        }
    }
    else if (input->system == SYSTEM_MESON) {
        if (input->task == TASK_3P0DECAY) {
            parse_qpc_system(system_json, input);
        }
        else {
            input->f1 = read_number_item(system_json, "f1")->valueint;
            input->f2 = read_number_item(system_json, "f2")->valueint;
            input->S = read_number_item(system_json, "S")->valuedouble;
            input->L = read_number_item(system_json, "L")->valuedouble;
            input->J = read_number_item(system_json, "J")->valuedouble;
        }
    }
    else if (input->system == SYSTEM_BARYON) {
        input->f1 = read_number_item(system_json, "f1")->valueint;
        input->f2 = read_number_item(system_json, "f2")->valueint;
        input->f3 = read_number_item(system_json, "f3")->valueint;
        input->J = read_number_item(system_json, "J")->valuedouble;
        input->P = read_number_item(system_json, "P")->valueint;
        input->sym12 = read_number_item(system_json, "sym12")->valueint;
        input->Lmax = read_number_item(system_json, "Lmax")->valueint;
    }
    else if (input->system == SYSTEM_MOLECUL2) {
        input->type1 = parse_obe_leg_name(read_string_item(system_json, "type1")->valuestring);
        input->type2 = parse_obe_leg_name(read_string_item(system_json, "type2")->valuestring);
        input->m1 = read_number_item(system_json, "m1")->valuedouble;
        input->m2 = read_number_item(system_json, "m2")->valuedouble;
        input->iso_I = read_number_item(system_json, "I")->valuedouble;
        input->iso_t1 = read_number_item(system_json, "t1")->valuedouble;
        input->iso_t2 = read_number_item(system_json, "t2")->valuedouble;
        input->S = read_number_item(system_json, "S")->valuedouble;
        input->L = read_number_item(system_json, "L")->valuedouble;
        input->J = read_number_item(system_json, "J")->valuedouble;
    }
    else if (input->system == SYSTEM_MOLECUL3) {
        input->type1 = parse_obe_leg_name(read_string_item(system_json, "type1")->valuestring);
        input->type2 = parse_obe_leg_name(read_string_item(system_json, "type2")->valuestring);
        input->type3 = parse_obe_leg_name(read_string_item(system_json, "type3")->valuestring);
        input->m1 = read_number_item(system_json, "m1")->valuedouble;
        input->m2 = read_number_item(system_json, "m2")->valuedouble;
        input->m3 = read_number_item(system_json, "m3")->valuedouble;
        input->J = read_number_item(system_json, "J")->valuedouble;
        input->P = read_number_item(system_json, "P")->valueint;
        input->Lmax = read_number_item(system_json, "Lmax")->valueint;
        input->iso_I = read_number_item(system_json, "I")->valuedouble;
        input->iso_t1 = read_number_item(system_json, "t1")->valuedouble;
        input->iso_t2 = read_number_item(system_json, "t2")->valuedouble;
        input->iso_t3 = read_number_item(system_json, "t3")->valuedouble;
    }
}

static void parse_cmi_basis(const cJSON *basis_json, argsInput_t *input)
{
    cJSON *color_json = read_array_item(basis_json, "color");
    cJSON *spin_json = read_array_item(basis_json, "spin");
    cJSON *item;
    int n;

    n = cJSON_GetArraySize(color_json);
    if (n < 1 || n > CMI_COLOR_MAX) {
        fprintf(stderr, "CMI color basis must contain 1 to %d channels\n", CMI_COLOR_MAX);
        exit(1);
    }
    input->ncolor = n;
    for (int i = 0; i < n; i++) {
        const char *name;
        int id;

        item = cJSON_GetArrayItem(color_json, i);
        if (!cJSON_IsString(item) || item->valuestring == NULL) {
            fprintf(stderr, "CMI color channel %d is not a string\n", i + 1);
            exit(1);
        }
        name = item->valuestring;
        if (strcmp(name, "meson") == 0) id = CMI_COLOR_MESON;
        else if (strcmp(name, "baryon") == 0) id = CMI_COLOR_BARYON;
        else if (strcmp(name, "tetra11") == 0) id = CMI_COLOR_TETRA11;
        else if (strcmp(name, "tetra33") == 0) id = CMI_COLOR_TETRA33;
        else if (strcmp(name, "tetra66") == 0) id = CMI_COLOR_TETRA66;
        else if (strcmp(name, "tetra88") == 0) id = CMI_COLOR_TETRA88;
        else if (strcmp(name, "penta688") == 0) id = CMI_COLOR_PENTA688;
        else if (strcmp(name, "penta388") == 0) id = CMI_COLOR_PENTA388;
        else if (strcmp(name, "penta11") == 0) id = CMI_COLOR_PENTA11;
        else if (strcmp(name, "hexa1010") == 0) id = CMI_COLOR_HEXA1010;
        else if (strcmp(name, "hexa6868") == 0) id = CMI_COLOR_HEXA6868;
        else if (strcmp(name, "hexa6838") == 0) id = CMI_COLOR_HEXA6838;
        else if (strcmp(name, "hexa3868") == 0) id = CMI_COLOR_HEXA3868;
        else if (strcmp(name, "hexa3838") == 0) id = CMI_COLOR_HEXA3838;
        else if (strcmp(name, "hexa11") == 0) id = CMI_COLOR_HEXA11;
        else {
            fprintf(stderr, "Unknown CMI color basis: %s\n", name);
            exit(1);
        }
        input->color_id[i] = id;
    }

    n = cJSON_GetArraySize(spin_json);
    if (n < 1 || n > CMI_SPIN_MAX) {
        fprintf(stderr, "CMI spin basis must contain 1 to %d channels\n", CMI_SPIN_MAX);
        exit(1);
    }
    input->nspin = n;
    for (int i = 0; i < n; i++) {
        item = cJSON_GetArrayItem(spin_json, i);
        if (!cJSON_IsObject(item)) {
            fprintf(stderr, "CMI spin channel %d is not an object\n", i + 1);
            exit(1);
        }
        input->spin_ch[i].s12 = read_number_or(item, "s12", 0.0);
        input->spin_ch[i].s34 = read_number_or(item, "s34", 0.0);
        input->spin_ch[i].s123 = read_number_or(item, "s123", 0.0);
        input->spin_ch[i].s45 = read_number_or(item, "s45", 0.0);
        input->spin_ch[i].s456 = read_number_or(item, "s456", 0.0);
        input->spin_ch[i].st = read_number_or(item, "st", 0.0);
        input->spin_ch[i].st3 = read_number_or(item, "st3", 0.0);
    }
}

static void parse_basis_section(const cJSON *root, argsInput_t *input)
{
    cJSON *basis_json = read_object_item(root, "basis");
    const char *type = read_string_item(basis_json, "type")->valuestring;

    if (strcmp(type, "GEM") == 0) input->basis = BASIS_GEM;
    else if (strcmp(type, "SHO") == 0) input->basis = BASIS_SHO;
    else if (strcmp(type, "CMI") == 0) input->basis = BASIS_CMI;
    else if (strcmp(type, "NONE") == 0) input->basis = BASIS_NONE;
    else {
        fprintf(stderr, "Unknown basis type: %s\n", type);
        exit(1);
    }

    if (input->task == TASK_FITTING && input->basis != BASIS_GEM && input->basis != BASIS_SHO) {
        fprintf(stderr, "FITTING meson supports GEM and SHO\n");
        exit(1);
    }

    if (input->basis == BASIS_GEM) {
        input->nmax = read_number_item(basis_json, "nmax")->valueint;
        input->rmax = read_number_item(basis_json, "rmax")->valuedouble;
        input->rmin = read_number_item(basis_json, "rmin")->valuedouble;
        input->theta = read_number_or(basis_json, "theta", 0.0);
    }
    else if (cJSON_GetObjectItemCaseSensitive(basis_json, "theta") != NULL) {
        fprintf(stderr, "Error: basis.theta is a GEM field.\n");
        exit(1);
    }
    else if (input->basis == BASIS_SHO) {
        input->nmax = read_number_item(basis_json, "nmax")->valueint;
        input->beta = read_number_item(basis_json, "beta")->valuedouble;
    }
    else if (input->basis == BASIS_CMI) {
        parse_cmi_basis(basis_json, input);
    }
    else if (input->basis == BASIS_NONE) {
        input->ncolor = 0;
        input->nspin = 0;
    }
}

static void parse_print_section(const cJSON *root, argsInput_t *input)
{
    cJSON *print_json = read_object_item(root, "print");
    const char *pot_str = read_string_item(print_json, "pot")->valuestring;
    const char *wfn_str = read_string_item(print_json, "wfn")->valuestring;

    input->print_pot = (strcmp(pot_str, "true") == 0) ? 1 : 0;
    input->print_wfn = (strcmp(wfn_str, "true") == 0) ? 1 : 0;
}

static void parse_fit_section(const cJSON *root, argsInput_t *input)
{
    cJSON *fit_json = read_object_item(root, "fit");
    const char *target = read_string_item(fit_json, "target")->valuestring;

    if (strcmp(target, "GISCREEN_MESON") == 0) input->target = FITTING_GISCREEN_MESON;
    else if (strcmp(target, "GISCREEN_BBBAR") == 0) input->target = FITTING_GISCREEN_BBBAR;
    else if (strcmp(target, "GISCREEN_BCBAR") == 0) input->target = FITTING_GISCREEN_BCBAR;
    else if (strcmp(target, "GISCREEN_BSBAR") == 0) input->target = FITTING_GISCREEN_BSBAR;
    else if (strcmp(target, "GISCREEN_CCBAR") == 0) input->target = FITTING_GISCREEN_CCBAR;
    else if (strcmp(target, "GISCREEN_CSBAR") == 0) input->target = FITTING_GISCREEN_CSBAR;
    else {
        fprintf(stderr, "Unknown fit target: %s\n", target);
        exit(1);
    }
}

void parse_input_file(const char *filename, argsInput_t *input)
{
    char *json_text = read_input_file(filename);
    const char *parse_error = NULL;
    cJSON *root = cJSON_Parse(json_text);

    if (!root) {
        parse_error = cJSON_GetErrorPtr();
        fprintf(stderr, "Invalid JSON input in %s", filename);
        if (parse_error) fprintf(stderr, " near: %.40s", parse_error);
        fprintf(stderr, "\n");
        free(json_text);
        exit(1);
    }

    strncpy(input->project, read_string_item(root, "project")->valuestring, 256);
    input->project[255] = '\0';

    parse_task_section(root, input);
    if (input->task == TASK_FITTING) {
        parse_basis_section(root, input);
        parse_fit_section(root, input);
    }
    else if (input->task == TASK_SCATTER || input->task == TASK_3P0DECAY) {
        parse_model_section(root, input);
        parse_system_section(root, input);
    }
    else {
        parse_basis_section(root, input);
        parse_model_section(root, input);
        parse_system_section(root, input);
        parse_print_section(root, input);
    }
    if (cJSON_GetObjectItemCaseSensitive(root, "scale") != NULL) {
        fprintf(stderr, "Error: put theta on the GEM basis. There is no scale object.\n");
        exit(1);
    }
    /* theta 0, or a GEM file that omits it, stays on the real drivers. */
    if (input->theta != 0.0) csm_check(input);

    cJSON_Delete(root);
    free(json_text);
}

void parse_param_GI(const char *filename, argsGIModel_t *args_model)
{
    char *json_text = read_input_file(filename);
    const char *parse_error = NULL;
    cJSON *root = cJSON_Parse(json_text);
    cJSON *param_json;

    if (!root) {
        parse_error = cJSON_GetErrorPtr();
        fprintf(stderr, "Invalid GI parameter JSON in %s", filename);
        if (parse_error) fprintf(stderr, " near: %.40s", parse_error);
        fprintf(stderr, "\n");
        free(json_text);
        exit(1);
    }

    param_json = read_object_item(root, "param");
    args_model->mn = read_number_item(param_json, "mn")->valuedouble;
    args_model->ms = read_number_item(param_json, "ms")->valuedouble;
    args_model->mc = read_number_item(param_json, "mc")->valuedouble;
    args_model->mb = read_number_item(param_json, "mb")->valuedouble;
    args_model->b = read_number_item(param_json, "b")->valuedouble;
    args_model->mu = read_number_or(param_json, "mu", 0.0);
    args_model->c = read_number_item(param_json, "c")->valuedouble;
    args_model->sigma_0 = read_number_item(param_json, "sigma_0")->valuedouble;
    args_model->s = read_number_item(param_json, "s")->valuedouble;
    args_model->epsilon_cont = read_number_item(param_json, "epsilon_cont")->valuedouble;
    args_model->epsilon_sov = read_number_item(param_json, "epsilon_sov")->valuedouble;
    args_model->epsilon_sos = read_number_item(param_json, "epsilon_sos")->valuedouble;
    args_model->epsilon_tens = read_number_item(param_json, "epsilon_tens")->valuedouble;

    cJSON_Delete(root);
    free(json_text);
}

void parse_param_NR(const char *filename, argsNRModel_t *args_model)
{
    char *json_text = read_input_file(filename);
    const char *parse_error = NULL;
    cJSON *root = cJSON_Parse(json_text);
    cJSON *param_json;

    if (!root) {
        parse_error = cJSON_GetErrorPtr();
        fprintf(stderr, "Invalid NR parameter JSON in %s", filename);
        if (parse_error) fprintf(stderr, " near: %.40s", parse_error);
        fprintf(stderr, "\n");
        free(json_text);
        exit(1);
    }

    param_json = read_object_item(root, "param");
    args_model->mn = read_number_item(param_json, "mn")->valuedouble;
    args_model->ms = read_number_item(param_json, "ms")->valuedouble;
    args_model->mc = read_number_item(param_json, "mc")->valuedouble;
    args_model->mb = read_number_item(param_json, "mb")->valuedouble;
    args_model->b = read_number_item(param_json, "b")->valuedouble;
    args_model->mu = read_number_or(param_json, "mu", 0.0);
    args_model->c = read_number_item(param_json, "c")->valuedouble;
    args_model->alpha_s = read_number_item(param_json, "alpha_s")->valuedouble;
    args_model->sigma = read_number_item(param_json, "sigma")->valuedouble;

    cJSON_Delete(root);
    free(json_text);
}

void parse_param_BAG(const char *filename, argsBAGModel_t *args_model)
{
    char *json_text = read_input_file(filename);
    const char *parse_error = NULL;
    cJSON *root = cJSON_Parse(json_text);
    cJSON *param_json;

    if (!root) {
        parse_error = cJSON_GetErrorPtr();
        fprintf(stderr, "Invalid MITBAG parameter JSON in %s", filename);
        if (parse_error) fprintf(stderr, " near: %.40s", parse_error);
        fprintf(stderr, "\n");
        free(json_text);
        exit(1);
    }

    param_json = read_object_item(root, "param");
    args_model->mn = read_number_item(param_json, "mn")->valuedouble;
    args_model->ms = read_number_item(param_json, "ms")->valuedouble;
    args_model->mc = read_number_item(param_json, "mc")->valuedouble;
    args_model->mb = read_number_item(param_json, "mb")->valuedouble;
    args_model->Bcs = read_number_item(param_json, "Bcs")->valuedouble;
    args_model->Bbs = read_number_item(param_json, "Bbs")->valuedouble;
    args_model->Bcc = read_number_item(param_json, "Bcc")->valuedouble;
    args_model->Bbc = read_number_item(param_json, "Bbc")->valuedouble;
    args_model->Bbb = read_number_item(param_json, "Bbb")->valuedouble;
    args_model->B = read_number_item(param_json, "B")->valuedouble;
    args_model->Z = read_number_item(param_json, "Z")->valuedouble;

    cJSON_Delete(root);
    free(json_text);
}

void parse_param_QMC(const char *filename, argsQMCModel_t *args_model, model_type_t model)
{
    char *json_text = read_input_file(filename);
    const char *parse_error = NULL;
    cJSON *root = cJSON_Parse(json_text);
    cJSON *param_json;

    if (!root) {
        parse_error = cJSON_GetErrorPtr();
        fprintf(stderr, "Invalid QMC parameter JSON in %s", filename);
        if (parse_error) fprintf(stderr, " near: %.40s", parse_error);
        fprintf(stderr, "\n");
        free(json_text);
        exit(1);
    }

    param_json = read_object_item(root, "param");
    args_model->mn = read_number_item(param_json, "mn")->valuedouble;
    args_model->ms = read_number_item(param_json, "ms")->valuedouble;
    args_model->mc = read_number_item(param_json, "mc")->valuedouble;
    args_model->mb = read_number_item(param_json, "mb")->valuedouble;
    args_model->B = read_number_item(param_json, "B")->valuedouble;
    args_model->Z = read_number_item(param_json, "Z")->valuedouble;
    args_model->m_sigma = read_number_item(param_json, "m_sigma")->valuedouble;
    args_model->m_omega = read_number_item(param_json, "m_omega")->valuedouble;
    args_model->m_rho = read_number_item(param_json, "m_rho")->valuedouble;
    args_model->g_sigma = read_number_item(param_json, "g_sigma")->valuedouble;
    args_model->g_omega = read_number_item(param_json, "g_omega")->valuedouble;
    args_model->g_rho = read_number_item(param_json, "g_rho")->valuedouble;
    args_model->lambda3 = read_number_or(param_json, "lambda3", 0.0);
    if (model == MODEL_QMCMOD) {
        args_model->g_sigma_B = read_number_item(param_json, "g_sigma_B")->valuedouble;
        args_model->delta = read_number_item(param_json, "delta")->valuedouble;
        if (args_model->g_sigma_B == 0.0 || !(args_model->delta > 0.0)) {
            fprintf(stderr, "QMCMOD needs g_sigma_B != 0 and delta > 0 in %s\n", filename);
            cJSON_Delete(root);
            free(json_text);
            exit(1);
        }
    }
    else if (model == MODEL_QMCSTAD) {
        if (cJSON_GetObjectItemCaseSensitive(param_json, "g_sigma_B")
            || cJSON_GetObjectItemCaseSensitive(param_json, "delta")) {
            fprintf(stderr, "QMCSTAD does not use g_sigma_B or delta in %s\n", filename);
            cJSON_Delete(root);
            free(json_text);
            exit(1);
        }
        args_model->g_sigma_B = 0.0;
        args_model->delta = 0.0;
    }
    else {
        fprintf(stderr, "parse_param_QMC called for %s\n", model_type_str[model]);
        cJSON_Delete(root);
        free(json_text);
        exit(1);
    }

    cJSON_Delete(root);
    free(json_text);
}

void parse_param_OBESTAT(const char *filename, argsOBEModel_t *args_model)
{
    char *json_text = read_input_file(filename);
    const char *parse_error = NULL;
    cJSON *root = cJSON_Parse(json_text);
    cJSON *param_json;

    if (!root) {
        parse_error = cJSON_GetErrorPtr();
        fprintf(stderr, "Invalid OBESTAT parameter JSON in %s", filename);
        if (parse_error) fprintf(stderr, " near: %.40s", parse_error);
        fprintf(stderr, "\n");
        free(json_text);
        exit(1);
    }

    param_json = read_object_item(root, "param");
    args_model->lambda = read_number_item(param_json, "lambda")->valuedouble;
    args_model->tensor_mass1 = read_number_item(param_json, "tensor_mass1")->valuedouble;
    args_model->tensor_mass2 = read_number_item(param_json, "tensor_mass2")->valuedouble;
    args_model->g_pi1 = read_number_item(param_json, "g_pi1")->valuedouble;
    args_model->g_pi2 = read_number_item(param_json, "g_pi2")->valuedouble;
    args_model->g_sigma1 = read_number_item(param_json, "g_sigma1")->valuedouble;
    args_model->g_sigma2 = read_number_item(param_json, "g_sigma2")->valuedouble;
    args_model->g_rho1 = read_number_item(param_json, "g_rho1")->valuedouble;
    args_model->g_rho2 = read_number_item(param_json, "g_rho2")->valuedouble;
    args_model->f_rho1 = read_number_or(param_json, "f_rho1", 0.0);
    args_model->f_rho2 = read_number_or(param_json, "f_rho2", 0.0);
    args_model->g_omega1 = read_number_item(param_json, "g_omega1")->valuedouble;
    args_model->g_omega2 = read_number_item(param_json, "g_omega2")->valuedouble;
    args_model->f_omega1 = read_number_or(param_json, "f_omega1", 0.0);
    args_model->f_omega2 = read_number_or(param_json, "f_omega2", 0.0);
    args_model->cc1 = (int)read_number_item(param_json, "cc1")->valuedouble;
    args_model->cc2 = (int)read_number_item(param_json, "cc2")->valuedouble;
    args_model->eta = read_number_item(param_json, "eta")->valuedouble;

    cJSON_Delete(root);
    free(json_text);
}

void parse_param_YUKAWA(const char *filename, argsYKWModel_t *args_model)
{
    char *json_text = read_input_file(filename);
    const char *parse_error = NULL;
    cJSON *root = cJSON_Parse(json_text);
    cJSON *param_json;
    cJSON *terms;
    int n, i;

    if (!root) {
        parse_error = cJSON_GetErrorPtr();
        fprintf(stderr, "Invalid YUKAWA parameter JSON in %s", filename);
        if (parse_error) fprintf(stderr, " near: %.40s", parse_error);
        fprintf(stderr, "\n");
        free(json_text);
        exit(1);
    }

    param_json = read_object_item(root, "param");
    terms = read_array_item(param_json, "terms");
    n = cJSON_GetArraySize(terms);
    if (n < 1 || n > YKW_TERM_MAX) {
        fprintf(stderr, "YUKAWA terms must contain 1 to %d entries in %s\n", YKW_TERM_MAX, filename);
        cJSON_Delete(root);
        free(json_text);
        exit(1);
    }
    args_model->nterm = n;
    for (i = 0; i < n; i++) {
        cJSON *term = cJSON_GetArrayItem(terms, i);
        if (!cJSON_IsObject(term)) {
            fprintf(stderr, "YUKAWA term %d is not an object in %s\n", i + 1, filename);
            cJSON_Delete(root);
            free(json_text);
            exit(1);
        }
        args_model->term[i].V = read_number_item(term, "V")->valuedouble;
        args_model->term[i].mu = read_number_item(term, "mu")->valuedouble;
        args_model->term[i].wigner = read_number_or(term, "wigner", 1.0);
        args_model->term[i].bartlett = read_number_or(term, "bartlett", 0.0);
        if (args_model->term[i].mu < 0.0) {
            fprintf(stderr, "YUKAWA term %d has negative mu in %s\n", i + 1, filename);
            cJSON_Delete(root);
            free(json_text);
            exit(1);
        }
    }

    cJSON_Delete(root);
    free(json_text);
}

/* 1 if key is a t_ij label, 0 if it is Ca or Rc, -1 otherwise. */
static int eft_key_tij(const char *key, double *tij)
{
    char *end = NULL;
    double v;

    if (key == NULL || key[0] == '\0'
        || strcmp(key, "Ca") == 0 || strcmp(key, "Rc") == 0) {
        return 0;
    }
    errno = 0;
    v = strtod(key, &end);
    if (end == key || end == NULL || *end != '\0' || errno != 0 || v < 0.0) {
        return -1;
    }
    *tij = v;
    return 1;
}

static void parse_eft_block(cJSON *block, argsEFTModel_t *model, const char *filename, const char *where)
{
    if (!cJSON_IsObject(block)) {
        fprintf(stderr, "EFTCONT %s must be an object in %s\n", where, filename);
        exit(1);
    }
    model->Ca = read_number_item(block, "Ca")->valuedouble;
    model->Rc = read_number_item(block, "Rc")->valuedouble;
    if (model->Rc <= 0.0) {
        fprintf(stderr, "EFTCONT %s Rc must be positive in %s\n", where, filename);
        exit(1);
    }
}

void parse_param_EFTCONT(const char *filename, argsEFTSet_t *set)
{
    char *json_text = read_input_file(filename);
    const char *parse_error = NULL;
    cJSON *root = cJSON_Parse(json_text);
    cJSON *param_json;
    cJSON *item;
    int has_flat = 0;

    if (set == NULL) {
        fprintf(stderr, "Error: parse_param_EFTCONT needs a parameter set.\n");
        exit(1);
    }
    memset(set, 0, sizeof(*set));
    if (!root) {
        parse_error = cJSON_GetErrorPtr();
        fprintf(stderr, "Invalid EFTCONT parameter JSON in %s", filename);
        if (parse_error) fprintf(stderr, " near: %.40s", parse_error);
        fprintf(stderr, "\n");
        free(json_text);
        exit(1);
    }

    param_json = read_object_item(root, "param");
    has_flat = cJSON_GetObjectItemCaseSensitive(param_json, "Ca") != NULL
        || cJSON_GetObjectItemCaseSensitive(param_json, "Rc") != NULL;
    for (item = param_json->child; item != NULL; item = item->next) {
        double tij = 0.0;
        int kind = eft_key_tij(item->string, &tij);
        int i;

        if (kind == 0) {
            continue;
        }
        if (kind < 0) {
            fprintf(stderr, "EFTCONT parameter key \"%s\" is not t_ij in %s\n", item->string, filename);
            exit(1);
        }
        if (has_flat) {
            fprintf(stderr, "EFTCONT file %s mixes an unlabelled contact with t_ij block \"%s\"\n",
                filename, item->string);
            exit(1);
        }
        if (set->n >= EFT_ISO_MAX) {
            fprintf(stderr, "EFTCONT file %s has more than %d isospin blocks\n", filename, EFT_ISO_MAX);
            exit(1);
        }
        for (i = 0; i < set->n; i++) {
            if (fabs(set->tij[i] - tij) < 1e-6) {
                fprintf(stderr, "EFTCONT file %s repeats t_ij=%.4g\n", filename, tij);
                exit(1);
            }
        }
        set->tij[set->n] = tij;
        parse_eft_block(item, &set->ch[set->n], filename, item->string);
        set->n++;
    }
    if (has_flat) {
        parse_eft_block(param_json, &set->ch[0], filename, "unlabelled channel");
        set->n = 1;
        set->tagged = 0;
    }
    else {
        if (set->n < 1) {
            fprintf(stderr, "EFTCONT parameter file %s needs Ca and Rc\n", filename);
            exit(1);
        }
        set->tagged = 1;
    }

    cJSON_Delete(root);
    free(json_text);
}

/* 1 if key is a t_ij label, 0 if it is V0/Vsig/VT, -1 otherwise. */
static int hal_key_tij(const char *key, double *tij)
{
    char *end = NULL;
    double v;

    if (key == NULL || key[0] == '\0'
        || strcmp(key, "V0") == 0 || strcmp(key, "Vsig") == 0 || strcmp(key, "VT") == 0) {
        return 0;
    }
    errno = 0;
    v = strtod(key, &end);
    if (end == key || end == NULL || *end != '\0' || errno != 0 || v < 0.0) {
        return -1;
    }
    *tij = v;
    return 1;
}

static void parse_hal_component(cJSON *block, const char *key, argsHALPoint_t *pt, int *n,
    const char *filename, const char *where)
{
    cJSON *arr = cJSON_GetObjectItemCaseSensitive(block, key);
    int i;

    *n = 0;
    if (arr == NULL) {
        return;
    }
    if (!cJSON_IsArray(arr)) {
        fprintf(stderr, "HALQCD %s %s must be an array in %s\n", where, key, filename);
        exit(1);
    }
    *n = cJSON_GetArraySize(arr);
    if (*n > HAL_PT_MAX) {
        fprintf(stderr, "HALQCD %s %s has %d points; the maximum is %d in %s\n",
            where, key, *n, HAL_PT_MAX, filename);
        exit(1);
    }
    for (i = 0; i < *n; i++) {
        cJSON *item = cJSON_GetArrayItem(arr, i);
        if (!cJSON_IsObject(item)) {
            fprintf(stderr, "HALQCD %s %s point %d is not an object in %s\n", where, key, i + 1, filename);
            exit(1);
        }
        pt[i].r = read_number_item(item, "r")->valuedouble;
        pt[i].V = read_number_item(item, "V")->valuedouble;
        if (pt[i].r < 0.0) {
            fprintf(stderr, "HALQCD %s %s point %d has negative r in %s\n", where, key, i + 1, filename);
            exit(1);
        }
        if (i > 0 && pt[i].r <= pt[i - 1].r) {
            fprintf(stderr, "HALQCD %s %s r must increase at point %d in %s\n", where, key, i + 1, filename);
            exit(1);
        }
    }
}

static void parse_hal_block(cJSON *block, argsHALModel_t *model, const char *filename, const char *where)
{
    if (!cJSON_IsObject(block)) {
        fprintf(stderr, "HALQCD %s must be an object in %s\n", where, filename);
        exit(1);
    }
    parse_hal_component(block, "V0", model->V0, &model->n0, filename, where);
    parse_hal_component(block, "Vsig", model->Vsig, &model->nsig, filename, where);
    parse_hal_component(block, "VT", model->VT, &model->nt, filename, where);
    if (model->n0 + model->nsig + model->nt < 1) {
        fprintf(stderr, "HALQCD %s in %s needs V0, Vsig, or VT\n", where, filename);
        exit(1);
    }
}

void parse_param_HALQCD(const char *filename, argsHALSet_t *set)
{
    char *json_text = read_input_file(filename);
    const char *parse_error = NULL;
    cJSON *root = cJSON_Parse(json_text);
    cJSON *param_json;
    cJSON *item;
    int has_flat = 0;

    if (set == NULL) {
        fprintf(stderr, "Error: parse_param_HALQCD needs a parameter set.\n");
        exit(1);
    }
    memset(set, 0, sizeof(*set));
    if (!root) {
        parse_error = cJSON_GetErrorPtr();
        fprintf(stderr, "Invalid HALQCD parameter JSON in %s", filename);
        if (parse_error) fprintf(stderr, " near: %.40s", parse_error);
        fprintf(stderr, "\n");
        free(json_text);
        exit(1);
    }

    param_json = read_object_item(root, "param");
    has_flat = cJSON_GetObjectItemCaseSensitive(param_json, "V0") != NULL
        || cJSON_GetObjectItemCaseSensitive(param_json, "Vsig") != NULL
        || cJSON_GetObjectItemCaseSensitive(param_json, "VT") != NULL;
    for (item = param_json->child; item != NULL; item = item->next) {
        double tij = 0.0;
        int kind = hal_key_tij(item->string, &tij);
        int i;

        if (kind == 0) {
            continue;
        }
        if (kind < 0) {
            fprintf(stderr, "HALQCD parameter key \"%s\" is not t_ij in %s\n", item->string, filename);
            exit(1);
        }
        if (has_flat) {
            fprintf(stderr, "HALQCD file %s mixes an unlabelled table with t_ij block \"%s\"\n",
                filename, item->string);
            exit(1);
        }
        if (set->n >= HAL_ISO_MAX) {
            fprintf(stderr, "HALQCD file %s has more than %d isospin blocks\n", filename, HAL_ISO_MAX);
            exit(1);
        }
        for (i = 0; i < set->n; i++) {
            if (fabs(set->tij[i] - tij) < 1e-6) {
                fprintf(stderr, "HALQCD file %s repeats t_ij=%.4g\n", filename, tij);
                exit(1);
            }
        }
        set->tij[set->n] = tij;
        parse_hal_block(item, &set->ch[set->n], filename, item->string);
        set->n++;
    }
    if (has_flat) {
        parse_hal_block(param_json, &set->ch[0], filename, "unlabelled channel");
        set->n = 1;
        set->tagged = 0;
    }
    else {
        if (set->n < 1) {
            fprintf(stderr, "HALQCD parameter file %s needs V0, Vsig, or VT\n", filename);
            exit(1);
        }
        set->tagged = 1;
    }

    cJSON_Delete(root);
    free(json_text);
}

void parse_param_QPC3P0(const char *filename, argsQPCModel_t *args_model)
{
    char *json_text = read_input_file(filename);
    const char *parse_error = NULL;
    cJSON *root = cJSON_Parse(json_text);
    cJSON *param_json;

    if (!root) {
        parse_error = cJSON_GetErrorPtr();
        fprintf(stderr, "Invalid QPC3P0 parameter JSON in %s", filename);
        if (parse_error) fprintf(stderr, " near: %.40s", parse_error);
        fprintf(stderr, "\n");
        free(json_text);
        exit(1);
    }

    param_json = read_object_item(root, "param");
    args_model->gamma = read_number_item(param_json, "gamma")->valuedouble;
    args_model->mq1 = read_number_item(param_json, "mq1")->valuedouble;
    args_model->mq2 = read_number_item(param_json, "mq2")->valuedouble;
    args_model->mq3 = read_number_item(param_json, "mq3")->valuedouble;

    cJSON_Delete(root);
    free(json_text);
}
