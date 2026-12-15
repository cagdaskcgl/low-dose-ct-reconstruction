# Modül A kullanım kılavuzu

MATLAB'da geçerli klasörü **ModuleA** olarak seçin. Image Processing Toolbox ve Statistics and Machine Learning Toolbox gereklidir.

## İlk deneme

```matlab
[R,out] = demo_AB;
```

Bu komut veri indirmeden çalışır. Yeni run klasörüne fantom ölçümlerini kaydeder ve referans görüntüyü, sinogramı ve dört filtre sonucunu gösterir. Komut penceresinde RMSE değerlerini görebilirsiniz. Grafik istemiyorsanız `[R,out] = demo_AB(false);` kullanın.

```matlab
test_AB(out);
addpath('integration')
R = run_A_to_B(out,'phantom_v45_I1000.mat');
```

## Gerçek kesitler

Önceki ModuleA_MATLAB.zip arşivinde ModuleA/data altındaki 30 DICOM dosyasını bu paketin data klasörüne yerel olarak kopyalayın. Orijinal verileri ve run klasörlerini GitHub'a yüklemeyin.

```matlab
out = run_module_A('full');
addpath('integration')
R = run_A_to_B(out,'CT01_v180_I10000.mat');
scores = test_AB(out);
```

Tam çalışmada 30 temiz kesit, ilk kesitin 16 varyasyonu, fantom referansı ve 16 fantom varyasyonu bulunur. 63 girdi için dört filtre 252 görüntü üretir. Kaydedilmiş Octave sonuçları results/octave klasöründedir. MATLAB çalışmanızın sonuçları farklı olabilir.

## Ekip içi veri aktarımı

Ölçüm dosyasını ve ona ait referansı birlikte kullanın. Fantom için gate.mat, CT01 varyasyonları için CT_01.mat gerekir. S.p ölçülmüş sinogramdır. Piksel tabanlı FBP için S.p/S.dx kullanın. Tekrar gürültü eklemeyin. Açılar S.theta, görüntü boyutu S.N içindedir. Modül B güncellenirse integration/run_A_to_B.m içindeki iki yerel filtre fonksiyonunu kontrol edin.

Bu çalışma eğitim amaçlıdır ve tanı için kullanılamaz.
