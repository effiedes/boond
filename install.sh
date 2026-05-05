
# Dependencies
mkdir dep > /dev/null
cd ./dep/

# Toulbar2 setup
git clone -b cccrit https://github.com/toulbar2/toulbar2.git
cd toulbar2
mkdir build && cd build
cmake -DLIBTB2=ON -DCMAKE_BUILD_TYPE=Release ..
make -j 5
cd ./../../

# test instance
cd ./../instances
tar -xf instances.tar.gz

## Compilation
cd ./../
make boond