# 원 안의 같은 원 24개: 최적 배치의 컴퓨터 보조 증명

작성: AI Assistant (2026-12-24). 계산과 문서 작성에 AI Assistant를 사용함.

## 결과

반지름 1인 원 24개가 들어가는 가장 작은 원의 반지름은

**R₂₄ = 5.651661091765436767579159131382441458964806443531…**

입니다. 이 반지름에서의 모든 배치는 24개 중 22개가 아래 핵심 배치 C*₂₄ (회전·반사 제외)와 정확히 같고,
나머지 2개는 떠도는 원(rattler)입니다.

* 핵심 배치: 경계 원 14개 + 안쪽 원 8개. 접촉 30개 + 경계 접촉 14개 = 44개 제약, 미지수 44(좌표 43 + b, 회전 고정).
  모든 제약에 양의 평형 응력(합 1일 때 최소 0.00323).
* R₂₄ − 1 = b* 는 그 44개 다항식 방정식의 유일한 해에서 나오는 대수적 수입니다(Krawczyk 상자 폭 6×10⁻⁵⁹).
* 떠도는 원 2개는 안쪽(중심에서 약 2.5와 2.7)에 있고, 수치 최적 위치에 둔 24개 배치가 반지름 R₂₄ 안에 실제로 들어감을
  구간 산술로 확인했습니다(`work/upper24.log`).

## 선행 연구와의 관계 (2026-12-24 확인)

* Packomania, 위키백과의 "Circle packing in a circle": n = 24 는 최적성 미증명으로 표시.
* 2026-12-20, Danil Pokulevskii 원고 "Computer-assisted optimality certificates for packings of 21, 22 and 23 congruent disks in a disk"
  (GitHub 이슈 wjinhui/packing37 #1 에서 공개, 외부 재검토는 일부): 21·22·23 개 증명 주장. 24 개에 대한 증명 주장은 찾지 못했습니다.
* 이 저장소의 바깥 4~13개 경우에 쓴 "묶음 탐색"은 위 원고의 coupled count–angle 탐색에서 착안해 우리 상자 탐색에 맞게 새로 쓴 것입니다.
  국소 단계(양의 평형 응력에 의한 강성)와 바깥 14개 경우의 단어별 탐색은 circle-in-circle-21, -22 와 같습니다.

## 방법

1. 반지름 방향 투영: 노름이 c(b) = b − 4/b 보다 큰 점을 경계로 밀어도 거리가 줄지 않음 → 경계 점 m개 + 안쪽 점 k = 24 − m개.
2. m = 4, …, 13: **묶음 탐색**. 안쪽 점을 각도 순으로 번호 붙이고, 이웃 안쪽 점 사이에 경계 점이 몇 개 있는지를
   단어로 고정하지 않고 정수 범위로 들고 다니며, 각도 차이·(각도 − a·개수) 차이·개수 차이의 세 행렬을 함께 닫습니다.
   반지름 상자를 나누다가 모든 노드가 필요조건에 걸리면 그 m 은 불가능합니다. 자세한 규칙은 `PROOF.md` 3절.
3. m = 14: 안/밖 순환 패턴(단어) 41,272개마다 반지름 상자 분기한정. C*₂₄ 와 핵심 22개가 겹치는 단어에서는
   핵심이 C*₂₄ 와 U_thr = 1.19×10⁻⁴ 안에 있는 상자를 수용합니다.
4. m ≤ 3 은 Oler·Groemer 부등식(안쪽 점 ≤ 20개), m ≥ 15 는 경계 점끼리의 최소 각도로 불가능.
5. 국소 강성 보조정리: 핵심이 U_thr 안에 있으면 C*₂₄ 와 정확히 같음 → R₂₄ = 1 + b*.

모든 판정은 엄밀한 산술로 합니다. 증명기 A 는 IEEE 반올림 뒤 한 ulp 넓히기와 2⁻⁴⁰ rad 정수 각도,
검증기 B 는 FPU 올림 모드 고정(하한은 부호 뒤집기)과 2⁻³⁶ rad 정수 각도를 쓰고, 코드를 따로 썼습니다.

## 실행 결과

두 프로그램 모두 모든 경우를 끝냈고 실패한 노드·단어는 없습니다.

| 경우 | 증명기 A | 검증기 B |
|---|---|---|
| m = 4~13 묶음 탐색 | 마디 452,628,886, 실패 0 | 마디 355,188,234, 실패 0 |
| m = 14 단어별 탐색 | 상자 22,045,594, 수용 742, 실패 0 | 상자 19,665,328, 수용 696, 실패 0 |

* 수용 상자는 모두 C*₂₄ 의 핵심 22개와 같은 패턴(떠도는 원 2개를 뺀 경우)인 단어에서만 나왔습니다.
* m 별 표는 `results/SUMMARY.md`, 실행 기록은 `results/A/`, `results/B/` 에 있습니다. 증명기 A 의 m = 14 분할 트리는
  `results/A/certA_m14.tar.gz` 입니다. 묶음 탐색은 분할 트리를 따로 저장하지 않습니다(결정적 계산이라 다시 돌리면 같은 마디 수가 나옴).
* 저장소 소스를 새로 빌드해 m = 4~7 (A), m = 6 (B) 를 다시 돌렸고 마디 수가 원래 실행과 같았습니다.
* 증명기 A 의 `TESTCSTAR` 자가 검사: C*₂₄ 자체를 담은 상자(폭 0, 10⁻⁶, 10⁻² )가 개수 고정·자유 두 경우 모두 버려지지 않음.

### 계산량 비교

같은 엔진을 단어별 탐색만으로 돌렸을 때 n = 24 는 약 1000 코어·시간으로 추정됐습니다(바깥 10개만 약 245 코어·시간).
묶음 탐색으로 바깥 10개는 83분, 4~13개 전체는 약 8 코어·시간에 끝났습니다.
같은 방법을 n = 22 에 적용하면 바깥 5~12개가 약 28분에 닫혀, 단어별 탐색(약 11 코어·시간)과 같은 결론을 줍니다.

떠도는 원이 2개인 단어에서는 떠도는 원의 반지름 구간을 0.5 보다 좁게 나누지 않도록 분할 규칙을 정했습니다
(`RTH=0.5`, 분할 순서만 바꾸는 설정이라 판정의 엄밀성과는 무관). 이전 기본값(10⁻³)에서는 최적 배치 단어 하나가 6시간 넘게 걸렸습니다.

## 파일

| 경로 | 내용 |
|---|---|
| `PROOF.md` | 묶음 탐색의 필요조건과 전파 규칙, n = 24 의 상수와 마무리 |
| `src/coupled.cpp` | 증명기 A, 묶음 탐색 (m = 4..13) |
| `src/provecc.cpp` | 증명기 A, 단어별 탐색 (m = 14, 떠도는 원 2개까지) |
| `src/checkcoupled.cpp` | 검증기 B, 묶음 탐색 (따로 작성) |
| `src/checkcc2.cpp` | 검증기 B, 단어별 탐색 (떠도는 원 2개까지) |
| `src/checkcc.cpp` | 검증기 B 의 n = 21, 22 판 (참고) |
| `src/cstar24.h` | 최적 배치의 엄밀 구간, b* 구간, U_thr, CIN |
| `work/` | 수치 후보, 고정밀 배치, Krawczyk 구간, 강성 상수, 위쪽 한계 확인, 요약 스크립트 |
| `results/` | 실행 기록, 요약 표, m = 14 분할 트리 |

## 실행

```
cd work
python3 refine_gen.py best24.npy core24.json
python3 local_gen.py core24.json cstar24_rig.json
python3 thr_gen.py core24.json cstar24_rig.json thr24.json
python3 upper_gen.py core24.json cstar24_rig.json
cd ..

g++ -O2 -march=native -include src/cstar24.h -o coupled24 src/coupled.cpp
g++ -O2 -march=native -include src/cstar24.h -o prove24 src/provecc.cpp
g++ -O2 -frounding-math -march=native -include src/cstar24.h -o checkc24 src/checkcoupled.cpp
g++ -O2 -frounding-math -march=native -include src/cstar24.h -o check24 src/checkcc2.cpp

./coupled24 <m> 0.3                      # m = 4..13 (여러 코어: ./coupled24 <m> 0.3 4e18 <w> <조각 수>)
./checkc24 <m> [<w> <조각 수>]           # m = 4..13
RTH=0.5 ./prove24 14 <w> <조각 수> cert.txt
RTH=0.5 ./check24 14 <w> <조각 수>
TESTCSTAR=0 ./coupled24 0                # 자가 검사
python3 work/summarize.py                # results/SUMMARY.md
```
