CFLAGS ?= -O2

ISOMEDIA_DIR = ../../26304_ANSI-C_source_code_v6_6_0/c-code/libbase
INCLUDES = -Ibasic_op -Iinclude_fx -Ilib_amr_fx -I$(ISOMEDIA_DIR)
CODEC_FLAGS = -std=c17 -fwrapv
ISOMEDIA_FLAGS = -Wno-incompatible-pointer-types -Wno-implicit-function-declaration \
                 -Wno-unused-result -Wno-multichar
BUILD_DIR = .build

COMMON_SOURCES := $(wildcard basic_op/*.c common_fx/*.c lib_amr_fx/*.c)
DECODER_SOURCES := $(wildcard decoder_fx/*.c stereo_fx_eks/*.c)
ENCODER_SOURCES := $(wildcard encoder_fx/*.c)
OBJECTS := $(patsubst %.c,$(BUILD_DIR)/%.o,$(COMMON_SOURCES) $(DECODER_SOURCES) $(ENCODER_SOURCES))
ISOMEDIA_OBJECTS := $(patsubst $(ISOMEDIA_DIR)/%.c,$(BUILD_DIR)/isomedia/%.o,$(wildcard $(ISOMEDIA_DIR)/*.c))

.PHONY: all clean
all: decoder-fx encoder-fx

decoder-fx: $(patsubst %.c,$(BUILD_DIR)/%.o,$(COMMON_SOURCES) $(DECODER_SOURCES)) $(ISOMEDIA_OBJECTS)
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

encoder-fx: $(patsubst %.c,$(BUILD_DIR)/%.o,$(COMMON_SOURCES) $(ENCODER_SOURCES)) $(ISOMEDIA_OBJECTS)
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

$(BUILD_DIR)/%.o: %.c Makefile
	@mkdir -p $(@D)
	$(CC) $(CPPFLAGS) $(INCLUDES) $(CODEC_FLAGS) $(CFLAGS) -MMD -MP -c -o $@ $<

$(BUILD_DIR)/isomedia/3gpfileformat.o: private ADAPTER_CPPFLAGS = -DAMRWBPLUS_FIXED_POINT

$(BUILD_DIR)/isomedia/%.o: $(ISOMEDIA_DIR)/%.c Makefile
	@mkdir -p $(@D)
	$(CC) $(CPPFLAGS) $(ADAPTER_CPPFLAGS) $(INCLUDES) $(CODEC_FLAGS) $(ISOMEDIA_FLAGS) $(CFLAGS) -MMD -MP -c -o $@ $<

-include $(OBJECTS:.o=.d) $(ISOMEDIA_OBJECTS:.o=.d)

clean:
	$(RM) -r $(BUILD_DIR) decoder-fx encoder-fx
