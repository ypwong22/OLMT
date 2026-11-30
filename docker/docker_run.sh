#Start a container with code on host (default)
docker run -t -i --hostname=docker --user modeluser \
  -v /Users/xingyihuang/elm_project/elm_spruce_lstm:/code \
  -v /Users/xingyihuang/elm_project/elm_spruce_lstm/elm_data:/inputdata \
  -v /Users/xingyihuang/elm_project/elm_spruce_lstm/elm_output:/output \
  elmv3 /bin/bash
