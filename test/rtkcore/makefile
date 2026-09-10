SRC = ../../src
APP = ../../app/consapp/rnx2rtkp/gcc
CFLAGS = -O2 -g -std=c99 -I$(SRC) -DNFREQ=5 -DENAGLO -DENAQZS -DENAGAL -DENACMP -DENAIRN
APP_OBJS = $(filter-out $(APP)/rnx2rtkp.o,$(wildcard $(APP)/*.o))
.PHONY: test app clean
test: build/test_engine
	./build/test_engine
app:
	$(MAKE) -C $(APP)
build:
	mkdir -p $@
build/test_engine: test_engine.c app | build
	$(CC) $(CFLAGS) -o $@ $< $(APP_OBJS) -lm -lrt
build/replay: app | build
	$(CC) $(CFLAGS) -o $@ $(REPLAY_SOURCE) $(APP_OBJS) callbacks.c -lm -lrt
clean:
	rm -f build/test_engine build/replay
