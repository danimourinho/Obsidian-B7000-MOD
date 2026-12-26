#!/usr/bin/make -f
# DSP-only LV2 build. NAME = the bundle name; the binary is <NAME>_dsp.so.
NAME = obsidian-b7000
FILES_DSP = ObsidianPlugin.cpp
include ../../dpf/Makefile.plugins.mk
# The mutex around loading a cabinet file. The MOD's C library keeps it apart; newer ones don't.
EXTRA_LIBS += -lpthread
TARGETS = lv2_dsp
all: $(TARGETS)
