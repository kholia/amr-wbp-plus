CFLAGS ?= -O2

CODEC_WARNINGS = -Wno-incompatible-pointer-types -Wno-implicit-function-declaration \
                 -Wno-unused-result -Wno-multichar
# GCC's -mpc64 selects a 53-bit x87 significand at program startup.
LEGACY_FLAGS = -m32 -march=i686 -mno-sse -mno-sse2 -mfpmath=387 \
               -fexcess-precision=fast -mpc64

COMMON_SOURCES := $(wildcard common/*.c lib_amr/*.c libbase/*.c)
HEADERS := $(wildcard include/*.h lib_amr/*.h libbase/*.h)
DECODER_SOURCES := $(COMMON_SOURCES) $(wildcard decoder/*.c)
ENCODER_SOURCES := $(COMMON_SOURCES) $(wildcard encoder/*.c)

.PHONY: dummy native-legacy
dummy: decoder-new encoder-new

native-legacy: decoder-native-legacy encoder-native-legacy

decoder-native-legacy encoder-native-legacy: private FLAVOR_FLAGS = $(LEGACY_FLAGS)

decoder-new decoder-native-legacy: $(DECODER_SOURCES) $(HEADERS) Makefile
	$(CC) $(CPPFLAGS) $(CODEC_WARNINGS) $(CFLAGS) $(FLAVOR_FLAGS) $(LDFLAGS) -s -o $@ $(filter %.c,$^) $(LDLIBS) -lm

encoder-new encoder-native-legacy: $(ENCODER_SOURCES) $(HEADERS) Makefile
	$(CC) $(CPPFLAGS) $(CODEC_WARNINGS) $(CFLAGS) $(FLAVOR_FLAGS) $(LDFLAGS) -s -o $@ $(filter %.c,$^) $(LDLIBS) -lm
