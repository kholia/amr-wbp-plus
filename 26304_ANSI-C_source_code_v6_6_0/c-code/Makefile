CFLAGS ?= -O2
AMRWBPLUS_BACKEND ?= float

CODEC_WARNINGS = -Wno-incompatible-pointer-types -Wno-implicit-function-declaration \
                 -Wno-unused-result -Wno-multichar
# GCC's -mpc64 selects a 53-bit x87 significand at program startup.
LEGACY_FLAGS = -m32 -march=i686 -mno-sse -mno-sse2 -mfpmath=387 \
               -fexcess-precision=fast -mpc64

COMMON_SOURCES := $(wildcard common/*.c lib_amr/*.c libbase/*.c)
HEADERS := $(wildcard include/*.h lib_amr/*.h libbase/*.h)
DECODER_SOURCES := $(COMMON_SOURCES) $(filter-out decoder/amrwbplus_decoder.c,$(wildcard decoder/*.c))
ENCODER_SOURCES := $(COMMON_SOURCES) $(wildcard encoder/*.c)
LIBRARY_BUILD := .libamrwbplus/$(AMRWBPLUS_BACKEND)
BACKEND_ARCHIVE := $(LIBRARY_BUILD)/libamrwbplus.a

ifeq ($(AMRWBPLUS_BACKEND),float)
LIBRARY_SOURCES := $(filter-out decoder/dec_wbplus.c libbase/%,$(DECODER_SOURCES))
LIBRARY_OBJECTS := $(patsubst %.c,$(LIBRARY_BUILD)/%.o,$(LIBRARY_SOURCES))
LIBRARY_FLAGS = $(CODEC_WARNINGS)
else ifeq ($(AMRWBPLUS_BACKEND),fixed)
FIXED_DIR := ../../26273_ANSI-C_source_code_v6_5_0/c-code
LIBRARY_SOURCES := $(filter-out $(FIXED_DIR)/decoder_fx/dec_wbplus_fx.c, \
                   $(wildcard $(addprefix $(FIXED_DIR)/,basic_op/*.c common_fx/*.c \
                   lib_amr_fx/*.c decoder_fx/*.c stereo_fx_eks/*.c)))
LIBRARY_OBJECTS := $(patsubst $(FIXED_DIR)/%.c,$(LIBRARY_BUILD)/%.o,$(LIBRARY_SOURCES))
LIBRARY_FLAGS = -std=c17 -fwrapv -DAMRWBPLUS_FIXED_POINT \
                $(addprefix -I$(FIXED_DIR)/,basic_op include_fx lib_amr_fx)
else
$(error AMRWBPLUS_BACKEND must be float or fixed)
endif
LIBRARY_OBJECTS += $(LIBRARY_BUILD)/decoder/amrwbplus_decoder.o

.PHONY: dummy native-legacy library libamrwbplus.a
dummy: decoder-new encoder-new

native-legacy: decoder-native-legacy encoder-native-legacy

decoder-native-legacy encoder-native-legacy: private FLAVOR_FLAGS = $(LEGACY_FLAGS)

decoder-new decoder-native-legacy: $(DECODER_SOURCES) $(HEADERS) Makefile
	$(CC) $(CPPFLAGS) $(CODEC_WARNINGS) $(CFLAGS) $(FLAVOR_FLAGS) $(LDFLAGS) -s -o $@ $(filter %.c,$^) $(LDLIBS) -lm

encoder-new encoder-native-legacy: $(ENCODER_SOURCES) $(HEADERS) Makefile
	$(CC) $(CPPFLAGS) $(CODEC_WARNINGS) $(CFLAGS) $(FLAVOR_FLAGS) $(LDFLAGS) -s -o $@ $(filter %.c,$^) $(LDLIBS) -lm

library: libamrwbplus.a

libamrwbplus.a: $(BACKEND_ARCHIVE)
	@cmp -s $< $@ || { tmp=$@.$$$$.tmp; cp $< $$tmp && mv -f $$tmp $@; }

$(BACKEND_ARCHIVE): $(LIBRARY_OBJECTS) Makefile
	@tmp=$@.$$$$.tmp; $(AR) rcs $$tmp $(LIBRARY_OBJECTS) && mv -f $$tmp $@

$(LIBRARY_BUILD)/%.o: %.c Makefile
	@mkdir -p $(@D)
	$(CC) $(CPPFLAGS) $(LIBRARY_FLAGS) $(CFLAGS) -fPIC -fvisibility=hidden -MMD -MP -c -o $@ $<

ifeq ($(AMRWBPLUS_BACKEND),fixed)
$(LIBRARY_BUILD)/%.o: $(FIXED_DIR)/%.c Makefile
	@mkdir -p $(@D)
	$(CC) $(CPPFLAGS) $(LIBRARY_FLAGS) $(CFLAGS) -fPIC -fvisibility=hidden -MMD -MP -c -o $@ $<
endif

-include $(LIBRARY_OBJECTS:.o=.d)
